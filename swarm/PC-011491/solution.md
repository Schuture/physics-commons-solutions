# Lenard-Balescu thermalization in the truncated toy hierarchy at $\kappa = 0$: complete proofs for $m_0 = 1$ ($d \ge 2$) and $m_0 = 2$ ($d \ge 8$)

## 1. Problem, Exact Scope, and Main Results

We study the simplified (toy) BBGKY hierarchy introduced by Duerinckx and Le Bihan (2025, arXiv:2511.10778, Eq. (1.15)) under assumptions (H1), (H3)–(H5), **with auxiliary velocity diffusion removed ($\kappa = 0$)**.

In the rescaled Fourier variables $\tau = t/N$, $\hat z_j = (k_j, v_j)$, $\hat\Dd^{m+1} = \{(\hat z_0,\ldots,\hat z_m)\in (\R^d\times\R^d)^{m+1} : \sum_{j=0}^m k_j = 0\}$, and
$$
g_m^{N,m_0}(\tau, \hat z_{[m]}) := \sqrt{\tfrac{N^m}{m!} M^{\otimes(m+1)}(v_{[m]})} \int_{(\R^d)^{m+1}} \Big(\prod_{j=0}^m e^{-i k_j \cdot x_j}\Big) G_m^{N,m_0}(N\tau, z_{[m]})\,dx_{[m]},
$$
with Maxwellian $M(v) = (\frac{\beta}{2\pi})^{d/2} e^{-\frac{\beta}{2}|v|^2}$ ($\beta > 0$), the hierarchy at $t_N = N$, $\kappa = 0$ reads (arXiv:2511.10778, Eq. (2.3)):
$$
\begin{cases}
\partial_\tau g_m^{N,m_0} + i N \hat L_m g_m^{N,m_0} = i\sqrt{N}\big(\hat S_m^+ g_{m+1}^{N,m_0} + \hat S_m^- g_{m-1}^{N,m_0}\big), & 0 \le m \le m_0,\\
g_m^{N,m_0}|_{\tau=0} = \mathfrak g\,\mathds1_{m=0}, & \mathfrak g := \sqrt{M}\,\mathfrak G,
\end{cases}
\tag{1}
$$
with $g_m^{N,m_0} \equiv 0$ for $m < 0$ or $m > m_0$, $\hat L_m = \sum_{j=0}^m k_j \cdot v_j$, and
$$
\hat S_m^- g_{m-1} = \sum_{j=0}^m \sum_{\substack{1 \le l \le m \\ l \ne j}} \hat S_{j,l}^{m,-} g_{m-1}, \qquad
\hat S_{m-1}^+ g_m = \sum_{j=0}^{m-1} \hat S_{j,m}^{m-1,+} g_m,
$$
$$
\hat S_{j,l}^{m,-} g_{m-1}(\hat z_{[m]}) = -\tfrac{1}{\sqrt{m}} \sqrt{M}(v_l)\,k_l \V(k_l) \cdot \nabla_{v_j} g_{m-1}(\hat z_{[m]\setminus\{j,l\}}, (k_j+k_l, v_j)),
$$
$$
\hat S_{j,m}^{m-1,+} g_m(\hat z_{[m-1]}) = \sqrt{m} \int_{\Dd} \sqrt{M}(v_m)\,k_m \V(k_m) \cdot \nabla_{v_j} g_m(\hat z_{[m]\setminus\{j\}}, (k_j-k_m, v_j))\,d^*\hat z_m,
$$
where $\V(k) = \int_{\R^d} e^{-ik\cdot x} \Vc(x)\,dx$, $d^*k = (2\pi)^{-d} dk$, $d^*\hat z = d^*k\,dv$.

**Convention on $\Vc$:** We assume $\Vc \in C^\infty_c(\R^d)$ is real-valued and even ($\Vc(-x) = \Vc(x)$), so $\V(k) \in \R$ is real, even, Schwartz ($\V \in \mathcal S(\R^d)$), and $\langle h_{m-1}, \hat S_{m-1}^+ g_m \rangle = \langle \hat S_m^- h_{m-1}, g_m \rangle$ holds exactly on symmetric functions (matching arXiv:2511.10778, Eq. (2.5); note that arXiv:2511.10778, Eq. (1.17) also writes $B_0(v) = \frac{\Lambda_\Vc}{|v|}(\Id - \frac{v\otimes v}{|v|^2})$, which strictly corresponds to radial $\Vc$). For general real even $\Vc \in C^\infty_c(\R^d)$, the limiting Landau diffusion tensor is
$$
A_0(v) := (B_0 * M)(v), \qquad B_0(w) := \int_{\R^d} (k \otimes k)\,\pi \V(k)^2 \delta(k\cdot w)\,d^*k,
\tag{2}
$$
which reduces to $\Lambda_\Vc |w|^{-1}(\Id - \hat w\otimes \hat w)$ with $\Lambda_\Vc = \frac{\omega_{d-1}}{d\omega_d}\int_{\R^d}|k|\pi\V(k)^2\,d^*k$ when $\Vc$ is radial. Let $g_0 = \sqrt{M}\,G_0$ solve the limiting Fokker-Planck equation
$$
\partial_\tau g_0 = \operatorname{div}_v(A_0(v)\nabla_v g_0), \qquad g_0|_{\tau=0} = \mathfrak g.
\tag{3}
$$
Let $\Lc\varphi(\alpha) = \int_0^\infty \varphi(\tau) e^{-(1+i\alpha)\tau}\,d\tau$ and $\3 f \3^2 = \int_\R \|f(\alpha)\|^2\,d^*\alpha$, $d^*\alpha = (2\pi)^{-1} d\alpha$, so Plancherel gives $\int_0^\infty e^{-2\tau} \|G_0^{N,m_0}(N\tau) - G_0(\tau)\|_{L^2(M\,dv)}^2\,d\tau = \3 \Lc g_0^{N,m_0} - \Lc g_0 \3^2$.

### Main Theorems

**Theorem 1 ($m_0 = 1$, $\kappa = 0$, $d \ge 2$).** *Let $m_0 = 1$, $\kappa = 0$, $d \ge 2$, $\beta > 0$, and let $\Vc \in C^\infty_c(\R^d)$ be any real even potential. For any $\mathfrak G \in C^\infty_c(\R^d)$ (in fact any $\mathfrak g = \sqrt{M}\mathfrak G \in H^4(\R^d)$), the unique unitary-group solution of (1) satisfies*
$$
\Big(\int_0^\infty e^{-2\tau} \|G_0^{N,1}(N\tau) - G_0(\tau)\|_{L^2(M\,dv)}^2\,d\tau\Big)^{1/2} \lesssim_{\Vc,\beta,d} N^{-1} \|\langle \nabla_{v_0} \rangle^4 \mathfrak g\|_{L^2(dv)},
$$
*where $G_0 = M^{-1/2} g_0$ solves (3) with $A_0$ given by (2). In particular, $G_0^{N,1}(N\tau, v) \to G_0(\tau, v)$ strongly in $L^2_{\mathrm{loc}}(\R_+; L^2(M\,dv))$.*

**Theorem 2 ($m_0 = 2$, $\kappa = 0$, $d \ge 8$).** *Let $m_0 = 2$, $\kappa = 0$, $d \ge 8$, $\beta > 0$, and let $\Vc \in C^\infty_c(\R^d)$ be a real even potential that either vanishes identically or satisfies $\V|_H \not\equiv 0$ on every hyperplane $H \subset \R^d$ through $0$ (in particular, this holds for every real radial $\Vc \in C^\infty_c(\R^d)$ and every real even $\Vc \in C^\infty_c(\R^d)$ with $\int_{\R^d}\Vc \ne 0$). For any $\mathfrak G \in C^\infty_c(\R^d)$, the unique unitary-group solution of (1) satisfies*
$$
\Big(\int_0^\infty e^{-2\tau} \|G_0^{N,2}(N\tau) - G_0(\tau)\|_{L^2(M\,dv)}^2\,d\tau\Big)^{1/2} \lesssim_{\Vc,\beta,d,\mathfrak G} N^{-1/48} \big(\log(2+N)\big)^C
$$
*for a constant $C$ depending only on $d$ (and explicitly, $\lesssim N^{-1/50}$). In particular, $G_0^{N,2}(N\tau, v) \to G_0(\tau, v)$ strongly in $L^2_{\mathrm{loc}}(\R_+; L^2(M\,dv))$.*

**What remains open:** Extending Theorem 2 to $m_0 \ge 3$ at $\kappa = 0$ ($d \ge d_0(m_0) = 28 m_0 + 70$), and removing the hyperplane non-vanishing hypothesis on $\V$ when $\Vc$ is non-radial with $\int \Vc = 0$ (e.g. $\Vc = \partial_{x_1}^2 \phi$). Section 7 outlines a candidate approach for $m_0 \ge 3$ via an un-nested Padé-Landau propagator plus a finite-order contraction correcting the nested hat mismatch.

**Note on prior literature:** arXiv:2511.10778 (Duerinckx–Le Bihan, Nov 2025) states Theorem 1.3 with $\kappa > 0$ (dropping the quantitative lower bound on $\kappa$ for $m_0 = 1$, while Lemma 5.1 still uses $\kappa > 0$ in Young's inequality to absorb $\nabla^{\ell+1}\tilde g_0^N$, and Propositions 3.3–3.4 and 3.6 require $\kappa \gg C_0^\Vc$ for $m_0 \ge 2$). arXiv:2602.16440 (Bodineau–Le Bris, Feb 2026) derives the linear Landau equation for a tagged particle in a free (ideal) gas with no bath-bath interactions in $d \ge 4$ by trajectorial/martingale methods. Neither settles $\kappa = 0$ for the truncated toy hierarchy with bath-bath interactions.

---

## 2. Self-Adjointness of the $\kappa = 0$ Hierarchy and Faddeeva Kernel Analysis

### Lemma 1 (Essential self-adjointness and Laplace-space energy bound)
Fix $m_0 \ge 1$, $N \ge 1$, and real even $\Vc \in C^\infty_c(\R^d)$. Let $\mathcal H^{(m_0)} = \bigoplus_{m=0}^{m_0} L^2_{\mathrm{sym}}(\hat\Dd^{m+1})$, where functions are symmetric in $(\hat z_1, \ldots, \hat z_m)$ and parameterized by unconstrained coordinates $(k_1,\ldots,k_m, v_0,\ldots,v_m) \in \R^{(2m+1)d}$ with $k_0 := -\sum_{j=1}^m k_j$. Define the symmetric operator $H$ on the Schwartz symmetric core $\mathcal C = \bigoplus_{m=0}^{m_0} \mathcal S_{\mathrm{sym}}(\hat\Dd^{m+1})$ by
$$
(H g)_m := N \hat L_m g_m - \sqrt{N}(\hat S_m^+ g_{m+1} + \hat S_m^- g_{m-1}).
$$
Then $H$ is essentially self-adjoint on $\mathcal C$, so $g^{N,m_0}(\tau) = e^{-i\tau H}(\mathfrak g\,\mathds1_{m=0})$ is the unique unitary $C_0$-group solution of (1), with $\|g_m^{N,m_0}(\tau)\| \le \|\mathfrak g\|$ for all $\tau \ge 0$. For every $\alpha \in \R$ and $\lambda = 1 + i\alpha$, $\Lc g^{N,m_0}(\alpha) = (\lambda + i H)^{-1}(\mathfrak g\,\mathds1_{m=0})$. Moreover, if $\tilde u(\alpha) \in \mathcal H^{(m_0)}$ satisfies $\langle (\bar\lambda - iH)\varphi, \tilde u(\alpha)\rangle = \langle \varphi, (\mathfrak g\,\mathds1_{m=0}) - \Lc R(\alpha)\rangle$ for all $\varphi \in \mathcal C$ and some $\Lc R(\alpha) \in \mathcal H^{(m_0)}$, then $\tilde u(\alpha) \in D(H)$ and
$$
\sum_{m=0}^{m_0} \|\Lc g_m^{N,m_0}(\alpha) - \tilde u_m(\alpha)\|^2 \le \sum_{m=0}^{m_0} \|\Lc R_m(\alpha)\|^2.
\tag{4}
$$

*Proof.* Apply Nelson's commutator theorem (Reed–Simon II, Thm. X.36') with the positive self-adjoint reference operator $\Lambda = \bigoplus_{m=0}^{m_0} \Lambda_m$, $\Lambda_m := 1 + |k_{[m]}|^2 + |v_{[m]}|^2 - \triangle_{v_{[m]}}$, where $|k_{[m]}|^2 = \sum_{j=0}^m |k_j|^2$ (symmetric in $k_1,\ldots,k_m$, essentially self-adjoint on $\mathcal C$ since the harmonic oscillator plus multiplication by $1 + |k_{[m]}|^2$ has a core in $\mathcal C$).
1. *Relative bound:* For $\psi \in \mathcal C$, $\|i\hat L_m \psi_m\| \le \frac{1}{2}\|(|k_{[m]}|^2 + |v_{[m]}|^2)\psi_m\| \le C\|\Lambda_m\psi_m\|$. By Cauchy-Schwarz and $\|k_l\V(k_l)\|_{L^2}\|\sqrt{M}\|_{L^2} < \infty$, $\|\hat S_{j,l}^{m,-}\psi_{m-1}\| + \|\hat S_{j,m}^{m-1,+}\psi_m\| \le C\|\nabla_v\psi\| \le C\|\Lambda^{1/2}\psi\|$. Hence $\|H\psi\| \le C_N \|\Lambda\psi\|$.
2. *Commutator bound:* For $\psi \in \mathcal C$, $[\Lambda_m, \hat L_m] = -2\sum_{j=0}^m k_j\cdot\nabla_{v_j}$, so $|\langle \psi_m, [\Lambda_m, \hat L_m]\psi_m\rangle| \le 2\|k_{[m]}\psi_m\|\|\nabla_{v_{[m]}}\psi_m\| \le \|\Lambda_m^{1/2}\psi_m\|^2$. For $\hat S^\pm$, adjointness gives
$$
\langle \Lambda\psi, (\hat S^+ + \hat S^-)\psi\rangle - \langle (\hat S^+ + \hat S^-)\psi, \Lambda\psi\rangle = 2i\,\Im \sum_{m=1}^{m_0} \langle \psi_m, (\Lambda_m \hat S_m^- - \hat S_m^- \Lambda_{m-1})\psi_{m-1}\rangle.
$$
For each term $\hat S_{j,l}^{m,-}$ (with $p_j := k_j + k_l$), the difference $\Lambda_m - \Lambda_{m-1}$ yields: (a) $(|v_l|^2 - \triangle_{v_l} + |k_l|^2)$ acting on $\sqrt{M}(v_l) k_l\V(k_l)$ (in $L^2_{\hat z_l}$ since $\V \in \mathcal S$), paired with $\psi_m$ and $\nabla_{v_j}\psi_{m-1}$, bounded by $C\|\psi_m\|\|\nabla_{v_j}\psi_{m-1}\|$; (b) $[|v_j|^2, \nabla_{v_j}] = -2v_j$, bounded by $C\|\psi_m\|\|v_j\psi_{m-1}\|$; (c) $(|k_j|^2 + |k_l|^2 - |p_j|^2)\nabla_{v_j} = (-2 p_j\cdot k_l + 2|k_l|^2)\nabla_{v_j}$, where integrating $\nabla_{v_j}$ by parts onto $\psi_m$ bounds the $-2p_j\cdot k_l$ term by $C\|\nabla_{v_j}\psi_m\|\|p_j\psi_{m-1}\|$, and the $2|k_l|^2$ term by $C\|\psi_m\|\|\nabla_{v_j}\psi_{m-1}\|$. Thus $|\langle \Lambda\psi, H\psi\rangle - \langle H\psi, \Lambda\psi\rangle| \le C_N \|\Lambda^{1/2}\psi\|^2$.
Therefore $H$ is essentially self-adjoint on $\mathcal C$, so $D(H) = D((H|_{\mathcal C})^*)$. The hypothesis on $\tilde u(\alpha)$ says $\langle H\varphi, \tilde u(\alpha)\rangle = \langle \varphi, i(\mathfrak g\mathds1_{m=0} - \Lc R(\alpha) - \lambda\tilde u(\alpha))\rangle$ for all $\varphi \in \mathcal C$, hence $\tilde u(\alpha) \in D(H)$ and $(\lambda + iH)(\Lc g^{N,m_0}(\alpha) - \tilde u(\alpha)) = \Lc R(\alpha)$. Taking the real part of the inner product with $\Lc g^{N,m_0}(\alpha) - \tilde u(\alpha)$ uses $\Re\lambda = 1$ and skew-adjointness of $iH$ to yield (4). $\square$

*(Remark on orthogonality $\int G_m M(v_j)\,dz_j = 0$: in the spatial variable $y_j = x_j - x_0$, this sets the hyperplane $\{k_j = 0\}$ integral against $\sqrt{M}(v_j)$ to zero, which is a measure-zero set in $L^2(\hat\Dd^{m+1})$; hence $L^2_{\mathrm{sym}}(\hat\Dd^{m+1})$ is the exact Hilbert space of (1).)*

### Lemma 2 (Faddeeva representation, Taylor expansion, and Landau tensor bounds)
Let $\beta > 0$ and $\Vc \in C^\infty_c(\R^d)$ be real and even. For $\varepsilon \ge 0$, $s \in \R$, $v \in \R^d$, define
$$
\mathcal A(\varepsilon, s, v) := \int_{\R^d} (k_2\otimes k_2)\V(k_2)^2 \int_{\R^d} \frac{M(v_2)}{\varepsilon + i(s + k_2\cdot(v_2 - v))}\,dv_2\,d^*k_2
= \int_{\R^d} (\hat k_2\otimes \hat k_2)|k_2|\V(k_2)^2\,\Phi\!\Big(\frac{\varepsilon}{|k_2|}, \frac{s - k_2\cdot v}{|k_2|}\Big)\,d^*k_2,
$$
where $\hat k_2 = k_2/|k_2|$ and $\Phi(\eta, r) := \int_\R \frac{m_1(u)}{\eta + i(u+r)}\,du = \sqrt{\frac{\pi\beta}{2}}\,w\big(\sqrt{\frac{\beta}{2}}(-r + i\eta)\big)$ for $\eta > 0$ (and its boundary value $\eta = 0^+$), with $m_1(u) = \sqrt{\frac{\beta}{2\pi}} e^{-\frac{\beta}{2}u^2}$ and the entire Faddeeva function $w(z) = e^{-z^2}\operatorname{erfc}(-iz)$. Let $\Phi_0(r) := \Phi(0^+, r) = \sqrt{\frac{\pi\beta}{2}}\,w(-\sqrt{\frac{\beta}{2}}r)$ and $\Psi(r) := \frac{i}{2}(\Phi_0(r) - \Phi_0(-r))$, which are entire functions on $\C$ satisfying $\Re\Phi_0(r) = \sqrt{\frac{\pi\beta}{2}} e^{-\frac{\beta}{2}r^2}$ and $\Psi(r) = -\Im\Phi_0(r) = \operatorname{p.v.}\int_\R \frac{m_1(u)}{u+r}\,du$ for $r \in \R$. Define the real symmetric matrix fields
$$
A_0(v) := \mathcal A(0^+, 0, v) = \pi\int_{\R^d}(\hat k_2\otimes \hat k_2)|k_2|\V(k_2)^2 m_1(\hat k_2\cdot v)\,d^*k_2,
\qquad
B(v) := \int_{\R^d}(\hat k_2\otimes \hat k_2)\V(k_2)^2 \Psi'(-\hat k_2\cdot v)\,d^*k_2.
$$
Then:
1. *(Identity with (2))* $A_0(v) = (B_0 * M)(v)$ for all $v \in \R^d$ and $d \ge 2$ (the imaginary part vanishes by $k_2 \to -k_2$ symmetry since $\Psi$ is odd and $\V$ is even).
2. *(Pointwise positivity and derivative bounds)* For all $\varepsilon > 0$, $s \in \R$, $v \in \R^d$, $\Re\mathcal A(\varepsilon, s, v) \ge 0$ and $\Im\mathcal A(\varepsilon, s, v)$ is real symmetric (hence $i\Im\mathcal A$ is skew-Hermitian). For all $r \in \R$ and $a,b \ge 0$, $|\partial_\eta^a \partial_r^b \Phi(\eta, r)| \le C_{a,b,\beta}$ uniformly on $\eta \ge 0, r \in \R$. Consequently, for $d \ge 2$ and all $\varepsilon \ge 0, s \in \R, v \in \R^d$:
$$
|\mathcal A(\varepsilon, s, v) - A_0(v)| + |\nabla_v(\mathcal A(\varepsilon, s, v) - A_0(v))| \le C(\varepsilon + |s|),
\tag{5}
$$
$$
|\mathcal A(\varepsilon, s, v) - A_0(v) + i s B(v)| + |\nabla_v(\mathcal A(\varepsilon, s, v) - A_0(v) + i s B(v))| \le C(\varepsilon + s^2),
\tag{6}
$$
$$
|\partial_s(\mathcal A(\varepsilon, s, v) - A_0(v) + i s B(v))| \le C(\varepsilon + |s|),
\tag{7}
$$
with $C$ depending only on $d, \beta, \Vc$. (Here $\partial_s \mathcal A(0^+, 0, v) = -i B(v)$ because $\partial_r\Re\Phi_0(r)$ is odd and vanishes under $k_2 \to -k_2$, while $\Psi'(r)$ is even.)
3. *(Uniform decay of $A_0, B$ and derivatives)* For all $d \ge 2$, $\gamma \in \N_0^d$, and $v \in \R^d$:
   - $|\partial_v^\gamma A_0(v)| \le C_\gamma \langle v \rangle^{-1}$, $|\nabla_v^m A_0(v)| \le C_m \langle v \rangle^{-2}$ for $m \ge 1$ (and for radial $\Vc$, $|\partial_v^\gamma A_0(v)| \le C_\gamma \langle v \rangle^{-1-|\gamma|}$).
   - For all $s \ge 1$ and $\xi, \eta \in \C^d$,
   $$
   |\xi^* (\partial_v^s A_0(v))\eta| \le C_s\,(\xi^* A_0(v)\xi)^{1/2}\,|\eta|.
   \tag{8}
   $$
   - $\|B(v)\| \le C\langle v \rangle^{-1}$, $|\hat v \cdot B(v)\xi| \le C\langle v \rangle^{-2}\log(2+|v|)|\xi|$ for all $v \ne 0, \xi \in \R^d$, and $|\nabla_v^m B(v)| \le C_m \langle v \rangle^{-1}$ for all $m \ge 1$.
4. *(Ellipticity lower bound)* Suppose $\Vc \not\equiv 0$ and $\V|_H \not\equiv 0$ on every hyperplane $H$ through $0$ (in particular, any nonzero radial $\Vc \in C^\infty_c(\R^d)$, or any real even $\Vc \in C^\infty_c(\R^d)$ with $\int\Vc \ne 0$). Then there exist $0 < c_0 \le C_0$ such that for all $v \in \R^d$ and $\xi = a\hat v + b\xi_\perp \in \R^d$ ($\xi_\perp \perp \hat v$, $a^2+b^2=1$),
$$
c_0\big(a^2 \langle v \rangle^{-3} + b^2 \langle v \rangle^{-1}\big) \le \xi \cdot A_0(v)\xi \le C_0 \langle v \rangle^{-1}.
\tag{9}
$$
   In particular, $A_0(v) \ge c_0 \langle v \rangle^{-3}\Id$ and
$$
\sup_{v\in\R^d} \|A_0(v)^{-1/2} B(v) A_0(v)^{-1/2}\,\langle v \rangle^{-1}\big(\log(2+|v|)\big)^{-1}\| \le C_1.
\tag{10}
$$
5. *(Complex extension bounds)* For $m \ge 0$, $|\Psi^{(m)}(x+iy)| \le C_{m,\beta} \langle x \rangle^{-1-m}$ uniformly for $x \in \R, |y| \le \langle x \rangle^{-1}$. For any $\sigma_0 \in (0, \frac{1}{100\beta}]$ and any $z, v \in \C^d \times \R^d$ with $|z - v| \le \sqrt{2}\sigma_0 \langle v \rangle^{-1}$:
$$
\big|m_1(-\hat k_2\cdot z) - m_1(-\hat k_2\cdot v)\big| \le 3\beta\sigma_0 e^{3\beta\sigma_0} m_1(-\hat k_2\cdot v),
\qquad
\|B(z) - B(v)\| \le C\sigma_0 \langle v \rangle^{-2},
\tag{11}
$$
   and $|\nabla_z^m A_0(z)| \le C_m \langle v \rangle^{-2}$ for all $m \ge 1$ (since $m_1^{(m)}$ has zero mean and decays exponentially, so the $t^0$ term vanishes in the $\hat k_2 = t\hat v + \sqrt{1-t^2}\omega$ expansion), $|\nabla_z B(z)| \le C\langle v\rangle^{-2}$ (since $\int_{\Sp^{d-2}} \omega^{\otimes 3} g(0,\omega)\,d\omega = 0$ by $\omega \to -\omega$ symmetry for $g(t,\omega) = \int_0^\infty r^{d-1}\V(r(t\hat v + \sqrt{1-t^2}\omega))^2\,dr$, and $|\Psi''(-u-iy)| \le C\langle u\rangle^{-3}$, $|\Psi'''(-u-iy)| \le C\langle u\rangle^{-4}$), and $|\nabla_z^m A_0(z)| + |\nabla_z^m B(z)| \le C_m \langle v \rangle^{-1}$ for all $m \ge 0$.

*Proof sketch (complete verification of every step).*
1. Change variables $v_2 = v + w$, split $w = u\hat k_2 + w_\perp$, and integrate $w_\perp$ to get the second formula for $\mathcal A(\varepsilon, s, v)$. At $\varepsilon \to 0^+$, $\Re\Phi_0(-\hat k_2\cdot v) = \sqrt{\frac{\pi\beta}{2}} e^{-\frac{\beta}{2}(\hat k_2\cdot v)^2} = \pi\int_{k_2\cdot(v_2-v)=0} M(v_2)\,dv_2$, giving $A_0(v) = (B_0 * M)(v)$.
2. For $\eta > 0$, $\Phi(\eta, r) = \int_0^\infty e^{-\eta t - itr - t^2/(2\beta)}\,dt$, so $|\partial_\eta^a \partial_r^b \Phi(\eta, r)| \le \int_0^\infty t^{a+b} e^{-t^2/(2\beta)}\,dt = C_{a,b,\beta}$ uniformly on $\eta \ge 0, r \in \R$! Thus (5) needs only $\int (1 + |k_2|)\V(k_2)^2\,dk_2 < \infty$ ($d \ge 1$ for $|\mathcal A - A_0|$, and $|k_2|^{-1}$ in $\partial_\eta\partial_r\Phi$ and $\partial_r^2\Phi$ for (6)–(7), finite for $d \ge 2$ since $|k_2|^{-1} \in L^1_{\mathrm{loc}}(\R^d)$). Explicitly, writing $f(\eta, s) = \Phi(\eta/|k_2|, (s - k_2\cdot v)/|k_2|)$, Taylor's theorem gives
$$
|f(\varepsilon, s) - f(0, 0) - s\,\partial_s f(0, 0)| \le \varepsilon\|\partial_\eta f\|_\infty + \tfrac{1}{2} s^2 \|\partial_s^2 f\|_\infty \le C(\varepsilon|k_2|^{-1} + s^2|k_2|^{-2}),
$$
and multiplying by $|k_2|\V(k_2)^2$ gives $\int (\varepsilon + s^2|k_2|^{-1})\V(k_2)^2\,dk_2 \le C(\varepsilon + s^2)$ in $d \ge 2$. Since $\nabla_v f = -\hat k_2 \partial_r f$ introduces no factor of $|k_2|^{-1}$, the same bound holds for $\nabla_v$ and for $\partial_s f(\varepsilon, s) - \partial_s f(0, 0)$ (using $\partial_\eta\partial_r$ and $\partial_r^2$, both costing $|k_2|^{-1}$).
3. For (8), since $|m_1^{(s)}(u)| \le C_s(1+|u|)^s m_1(u)$, Cauchy-Schwarz with respect to the positive measure $d\mu_v(k_2) = \pi|k_2|\V(k_2)^2 m_1(\hat k_2\cdot v)\,d^*k_2$ yields
$$
|\xi^*(\partial_v^s A_0(v))\eta| \le C_s \Big(\int |\hat k_2\cdot\xi|^2\,d\mu_v\Big)^{1/2} \Big(\int |\hat k_2\cdot\eta|^2 (1+|\hat k_2\cdot v|)^{2s}\,d\mu_v\Big)^{1/2} \le C_s'(\xi^* A_0(v)\xi)^{1/2}|\eta|,
$$
using $\sup_u (1+|u|)^{2s} m_1(u) < \infty$. Decay of $B(v)$ follows from $|\Psi^{(m)}(r)| \le C_m\langle r\rangle^{-1-m}$ (proved in item 5): for $|v| \ge 2$, split into $|\hat k_2\cdot\hat v| \le \frac{1}{2}$ (use $t = \hat k_2\cdot\hat v$, $dt = |v|^{-1} du$: $\int |u|\langle u\rangle^{-2}\,du \le C\log(2+|v|)$ gives $|\hat v\cdot B(v)\xi| \le C\langle v\rangle^{-2}\log(2+|v|)|\xi|$ and $\int \langle u\rangle^{-2}\,du \le C$ gives $\|B(v)\| \le C\langle v\rangle^{-1}$) and $|\hat k_2\cdot\hat v| > \frac{1}{2}$ (where $|\Psi'(-\hat k_2\cdot v)| \le C\langle v\rangle^{-2}$). For radial $\Vc$, $A_0(v) = \Lambda_\Vc \nabla^2(|v|)*M$ gives $|\partial_v^\gamma A_0(v)| \le C_\gamma\langle v\rangle^{-1-|\gamma|}$ by splitting $|v_*| \le |v|/2$ and $|v_*| > |v|/2$ (since $\nabla^2|w| \in L^1_{\mathrm{loc}}(\R^d)$ for $d \ge 2$).
4. For (9), write $\hat k_2 = t\hat v + \sqrt{1-t^2}\omega$ ($\omega \in \Sp^{d-2}_{\hat v}$, with $\Sp^0 = \{\pm\omega\}$ for $d=2$), change $t = u/|v|$ for $|v| \ge R_0$, and expand $(a t + b\sqrt{1-t^2}\omega\cdot\xi_\perp)^2 = (\tilde a u + b\omega\cdot\xi_\perp)^2 + O(|v|^{-1}(\tilde a^2 + b^2))$ with $\tilde a = a/|v|$. The cross term $\int_\R u m_1(u)\,du = 0$ vanishes identically, leaving
$$
\xi\cdot A_0(v)\xi = \tfrac{\pi}{|v|}\Big(\tfrac{a^2}{|v|^2}\beta^{-1} G_{\hat v} + b^2 F_{\hat v,\xi_\perp} + O(|v|^{-1}(a^2|v|^{-2}+b^2))\Big),
$$
where $G_{\hat v} = \int_{H_{\hat v}}|k|\V(k)^2\,d\mathcal H^{d-1}(k) > 0$ and $F_{\hat v,\xi_\perp} = \int_{H_{\hat v}}(\hat k\cdot\xi_\perp)^2|k|\V(k)^2\,d\mathcal H^{d-1}(k) > 0$ (since $\V|_{H_{\hat v}} \not\equiv 0$ is real-analytic and $\hat k\cdot\xi_\perp \ne 0$ a.e. on $H_{\hat v}$). Compactness of $\{(\hat v,\xi_\perp)\in\Sp^{d-1}\times\Sp^{d-1} : \xi_\perp\perp\hat v\}$ gives uniform positive lower bounds on $G_{\hat v}, F_{\hat v,\xi_\perp}$ for $|v| \ge R_0$; for $|v| \le R_0$, $A_0(v)$ is continuous and strictly positive definite (if $\xi\cdot A_0(v)\xi = 0$ then $(\hat k_2\cdot\xi)\V(k_2) \equiv 0$, contradicting $\Vc \not\equiv 0$). Bound (10) follows from (9) and item 3: for $\xi = a\hat v + b\xi_\perp$,
$$
|\xi\cdot B(v)\xi| \le C\langle v\rangle^{-2}\log(2+|v|)(a^2 + 2|a||b|) + C\langle v\rangle^{-1} b^2 \le C'\langle v\rangle\log(2+|v|)(a^2\langle v\rangle^{-3} + b^2\langle v\rangle^{-1}).
$$
5. For $\Im z > 0$, $w(z) = \frac{i}{\pi}\int_\R \frac{e^{-t^2}}{z-t}\,dt$ satisfies $w(z) = \frac{i}{\sqrt{\pi}z} + \frac{i}{\pi}\int_\R \frac{t e^{-t^2}}{z(z-t)}\,dt$; for $\Re z \ge 2, \Im z \ge 0$, splitting $|t| \le \frac{1}{2}\Re z$ and $|t| > \frac{1}{2}\Re z$ (shifting $t \mapsto t - i$ on the tail so $\Im(z-t) \ge 1$) yields $|w(z)| \le C|z|^{-1}$. For $\Im z < 0$, $w(z) = 2e^{-z^2} - w(-z)$ gives $|w(z)| \le C\langle\Re z\rangle^{-1}$ whenever $|\Im z| \le 2\langle\Re z\rangle^{-1}$. Since $\Psi(r) = \frac{i}{2}(\Phi_0(r) - \Phi_0(-r))$, Cauchy's integral formula on $B(r, \frac{1}{2}\langle r\rangle^{-1})$ (for $|\Re r| \ge 3$, $|\Im r| \le \langle\Re r\rangle^{-1}$, and boundedness on $|\Re r| \le 3$) gives $|\Psi^{(m)}(x+iy)| \le C_m\langle x\rangle^{-1-m}$. For $|z-v| \le \sqrt{2}\sigma_0\langle v\rangle^{-1}$, putting $x = -\hat k_2\cdot v$ and $\Delta = -\hat k_2\cdot(z-v)$ gives $|x\Delta| \le \sqrt{2}\sigma_0$ and $|\Delta| \le \sqrt{2}\sigma_0\langle x\rangle^{-1}$, proving (11) via $|e^w - 1| \le |w|e^{|w|}$ and $\int |\V(k_2)|^2\langle \hat k_2\cdot v\rangle^{-3}\,d^*k_2 \le C\langle v\rangle^{-1}$. $\square$

---

## 3. Proof of Theorem 1 ($m_0 = 1$, $\kappa = 0$, $d \ge 2$)

**Step 1 (Regularity of the limiting Fokker-Planck solution $g_0$).** Consider (3) with $\mathfrak g \in H^\ell(\R^d)$. Adding $\varepsilon(-\triangle_v)$ for $\varepsilon > 0$ gives a uniformly elliptic equation with $C^\infty_b$ coefficients; its unique solution $g_0^\varepsilon$ satisfies the Laplace-space equation $(\lambda - \operatorname{div}_v((A_0 + \varepsilon\Id)\nabla_v))\Lc g_0^\varepsilon(\alpha) = \mathfrak g$. Applying $\nabla_v^m$ ($0 \le m \le \ell$), testing with $\nabla_v^m \Lc g_0^\varepsilon(\alpha)$, taking the real part, and using (8) with Young's inequality yields
$$
\|\nabla_v^m \Lc g_0^\varepsilon(\alpha)\|^2 + \langle \nabla_v^{m+1}\Lc g_0^\varepsilon(\alpha), (A_0 + \varepsilon\Id)\nabla_v^{m+1}\Lc g_0^\varepsilon(\alpha)\rangle \le \|\nabla_v^m \Lc g_0^\varepsilon(\alpha)\|\|\nabla_v^m \mathfrak g\| + \tfrac{1}{2}\langle \nabla_v^{m+1}\Lc g_0^\varepsilon(\alpha), A_0\nabla_v^{m+1}\Lc g_0^\varepsilon(\alpha)\rangle + C_m \sum_{s=1}^m \|\nabla_v^{m+1-s}\Lc g_0^\varepsilon(\alpha)\|^2.
$$
By induction on $m$ and passing to $\varepsilon \to 0^+$ (note this requires no lower bound on $A_0(v)$, covering even $\Vc \equiv 0$ and non-radial $\Vc$!), for every $\ell \ge 0$ and $\alpha \in \R$,
$$
\|\langle\nabla_v\rangle^\ell \Lc g_0(\alpha)\|_{L^2} \lesssim_\ell \|\langle\nabla_v\rangle^\ell \mathfrak g\|_{L^2}, \qquad
\3 \langle\nabla_v\rangle^\ell \Lc g_0 \3 \lesssim_\ell \|\langle\nabla_v\rangle^\ell \mathfrak g\|_{L^2}.
\tag{12}
$$
Moreover, taking the Laplace transform of (3) gives $(1+i\alpha)\nabla_v^m \Lc g_0 = \nabla_v^m \mathfrak g + \nabla_v^m \operatorname{div}_v(A_0\nabla_v \Lc g_0)$, so using $|\partial_v^\gamma A_0| \le C_\gamma$ and (12) for $\ell = 4$ gives
$$
\3 (1 + |\alpha|)\langle\nabla_v\rangle^2 \Lc g_0 \3 \lesssim \|\langle\nabla_v\rangle^4 \mathfrak g\|_{L^2}.
\tag{13}
$$

**Step 2 (Exact Schur complement for $m_0 = 1$, $\kappa = 0$).** Fix $N \ge 1$ and $\alpha \in \R$, $\lambda = 1 + i\alpha$. Define $A_0^N(\alpha, v) := \mathcal A(N^{-1}, \alpha/N, v)$. For fixed $N$, write $p = \frac{\lambda}{N} + ik_1\cdot(v_1 - v)$, so $|p|^{-2} = N\Re(p^{-1})$ and $|\nabla_v^m(p^{-1})| \le m! |k_1|^m N^m \Re(p^{-1})$. By Cauchy-Schwarz with respect to the positive measure $|\V(k_1)|^2 M(v_1)\Re(p^{-1})\,d^*k_1 dv_1$, we have $|\xi^*(\partial_v^m A_0^N(\alpha, v))\eta| \le C_{m,N}(\xi^*\Re A_0^N(\alpha, v)\xi)^{1/2}|\eta|$ for all $m \ge 1$! Hence solving $(\lambda - \operatorname{div}_v((A_0^N + \varepsilon\Id)\nabla_v)) w^\varepsilon = \mathfrak g$ and applying the exact same induction as in Step 1 gives $\|w^\varepsilon\|_{H^2} \le C_N \|\mathfrak g\|_{H^2}$ uniformly in $\varepsilon > 0$ (using that $i\Im A_0^N$ is skew-Hermitian, so $\Re\langle\nabla^{m+1}w^\varepsilon, A_0^N\nabla^{m+1}w^\varepsilon\rangle = \langle\nabla^{m+1}w^\varepsilon, (\Re A_0^N)\nabla^{m+1}w^\varepsilon\rangle \ge 0$). Passing $\varepsilon \to 0^+$ yields a strong solution $w \in H^2(\R^d)$ of
$$
\big(1 + i\alpha - \operatorname{div}_v(A_0^N(\alpha, v)\nabla_v)\big) w = \mathfrak g.
\tag{14}
$$
Set $w_1 := \frac{i}{\sqrt{N}}(\frac{\lambda}{N} + i\hat L_1)^{-1} \hat S_1^- w$. Since $|(\frac{\lambda}{N} + i\hat L_1)^{-1}| \le N$, $|\nabla_{v_0}(\frac{\lambda}{N} + i\hat L_1)^{-1}| \le N^2|k_1|$, and $w \in H^2(\R^d)$, we have $w_1 \in H^1(\hat\Dd^2)$ with $\hat L_1 w_1 \in L^2(\hat\Dd^2)$ and $\hat S_0^+ w_1 = -\frac{i}{\sqrt{N}}\operatorname{div}_v(A_0^N\nabla_v w)$ (so $i\sqrt{N}\hat S_0^+ w_1 = -\hat S_0^+(\frac{\lambda}{N}+i\hat L_1)^{-1}\hat S_1^- w = +\operatorname{div}_v(A_0^N\nabla_v w)$). Direct integration by parts against any $\varphi \in \mathcal C$ confirms $\langle(\bar\lambda - iH)\varphi, (w, w_1)\rangle = \langle\varphi, (\mathfrak g, 0)\rangle$. By Lemma 1, $\Lc g_0^{N,1}(\alpha) = w \in H^2(\R^d)$!

**Step 3 (Convergence rate $O(N^{-1})$).** Subtracting $(1+i\alpha - \operatorname{div}_v(A_0\nabla_v))\Lc g_0 = \mathfrak g$ from (14) gives
$$
\big(1 + i\alpha - \operatorname{div}_v(A_0^N(\alpha, v)\nabla_v)\big)(\Lc g_0^{N,1}(\alpha) - \Lc g_0(\alpha)) = \operatorname{div}_v\big((A_0^N(\alpha, v) - A_0(v))\nabla_v \Lc g_0(\alpha)\big).
$$
Since $\Lc g_0^{N,1}(\alpha) - \Lc g_0(\alpha) \in H^2(\R^d)$, testing with $\overline{\Lc g_0^{N,1}(\alpha) - \Lc g_0(\alpha)}$, taking the real part, and using $\Re A_0^N(\alpha, v) \ge 0$ pointwise yields
$$
\|\Lc g_0^{N,1}(\alpha) - \Lc g_0(\alpha)\|_{L^2} \le \big\|\operatorname{div}_v\big((A_0^N(\alpha, \cdot) - A_0)\nabla_v \Lc g_0(\alpha)\big)\big\|_{L^2}.
$$
By Lemma 2, Eq. (5) with $\varepsilon = 1/N$ and $s = \alpha/N$ (valid for all $d \ge 2$),
$$
|A_0^N(\alpha, v) - A_0(v)| + |\nabla_v(A_0^N(\alpha, v) - A_0(v))| \le C\,\frac{1 + |\alpha|}{N}.
$$
Thus $\|\Lc g_0^{N,1}(\alpha) - \Lc g_0(\alpha)\|_{L^2} \le \frac{C}{N}(1 + |\alpha|)\|\langle\nabla_v\rangle^2 \Lc g_0(\alpha)\|_{L^2}$. Squaring, integrating over $d^*\alpha$, and invoking (13) yields $\3\Lc g_0^{N,1} - \Lc g_0\3 \le \frac{C}{N}\|\langle\nabla_v\rangle^4 \mathfrak g\|_{L^2}$, completing the proof of Theorem 1. $\square$

---

## 4. Padé-Landau Modified Propagator for $m_0 = 2$, $\kappa = 0$

Assume the hypotheses of Theorem 2 with $\Vc \not\equiv 0$ (if $\Vc \equiv 0$, $G_0^{N,2}(N\tau) = G_0(\tau) = \mathfrak G$ identically). Set the parameters:
$$
\mu_N := N^{-1/4}, \qquad M_N := C_B\,N^{1/16}\log(2+N), \qquad \delta_N := N^{-7/24}, \qquad K := 50, \qquad \ell_{\max} := 2K + 2 = 102,
$$
where $C_B > 0$ (depending only on $d, \beta, \Vc$) is chosen via (10) so that
$$
\sup_{v\in\R^d} \big\|A_0(v)^{-1/2} e^{-\frac{1}{2}\mu_N |v|^4} B(v) A_0(v)^{-1/2}\big\| \le \tfrac{1}{8} M_N \qquad \text{for all } N \ge 1.
\tag{15}
$$
(Indeed, for $|v| \le \mu_N^{-1/4}(\log(2+N))^{1/4}$ one has $\langle v\rangle\log(2+|v|) \le C N^{1/16}\log(2+N)$, and for larger $|v|$ one has $e^{-\frac{1}{2}\mu_N|v|^4} \le (2+N)^{-1/2}$ times a decaying factor.)

For fixed $\alpha \in \R$ ($\lambda := 1 + i\alpha$) and $k \in \R^d$ (identifying $\hat\Dd^2$ with $\R^d_k \times \R^{2d}_{v_0,v_1}$ via $k_0 = -k, k_1 = k$), define
$$
s := \tfrac{\alpha}{N} + k\cdot(v_1 - v_0) \in \R, \qquad \zeta := \tfrac{\lambda}{N} + ik\cdot(v_1 - v_0) = \tfrac{1}{N} + is,
$$
and the Padé-Landau coefficient matrices (for $z \in \C^d$ and $\zeta' \in \C$ with $\Re\zeta' > 0$):
$$
\mathcal A^{\mathrm{mod}}(\zeta', z) := A_0(z) - p_N(\zeta')\,e^{-\mu_N (z^2)^2} B(z), \qquad p_N(\zeta') := \frac{\zeta'}{1 + 2 M_N \zeta'}, \qquad z^2 := \sum_{a=1}^d z_a^2.
\tag{16}
$$
Observe the elementary half-plane bound: for **all** $\zeta' \in \C$ with $\Re\zeta' \ge 0$,
$$
|p_N(\zeta')| = \frac{|\zeta'|}{\sqrt{(1 + 2M_N\Re\zeta')^2 + (2M_N\Im\zeta')^2}} \le \frac{1}{2 M_N},
\qquad
\big|\partial_{\zeta'}^r p_N(\zeta')\big| \le r!(2M_N)^{r-1} \quad (r \ge 1).
\tag{17}
$$
(For $r = 1$: $|p_N'(\zeta')| = |1 + 2M_N\zeta'|^{-2} \le 1$, with **no** $M_N$ loss!)

Define the modified $m=1$ operator on $L^2(\R^{2d}_{v_0,v_1})$ by
$$
\mathcal M_1 := \zeta + \tfrac{1}{N}\mathcal L_{\mathrm{mod}}, \qquad \mathcal L_{\mathrm{mod}} := -\sum_{j=0}^1 \operatorname{div}_{v_j}\big(\mathcal A^{\mathrm{mod}}(\zeta, v_j)\nabla_{v_j}\big).
\tag{18}
$$
For real $v_0, v_1$ and $\Re\zeta' \ge 0$, (15) and (17) imply $\Re_{\mathrm{entry}}\mathcal A^{\mathrm{mod}}(\zeta', v_j) \ge \frac{7}{8} A_0(v_j) \ge \frac{1}{2} A_0(v_j) > 0$ (and $i\Im_{\mathrm{entry}}\mathcal A^{\mathrm{mod}}$ is skew-Hermitian). Hence $\mathcal M_1$ is strictly accretive and invertible on $L^2(\R^{2d})$ with $\|\mathcal M_1^{-1}\|_{L^2\to L^2} \le N$.

### Lemma 3 (Weighted $H^\ell$ estimates for $g_0$ and $\mathcal M_1^{-1}$)
Let $\eta > 0$ be a small constant depending only on $d, \beta, \Vc$.
1. *(Exponential-weight regularity of $g_0$)* For all $\ell \ge 0$, $\3 e^{\eta\langle v_0\rangle} \langle\nabla_{v_0}\rangle^\ell \Lc g_0 \3 \lesssim_\ell \|e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^\ell \mathfrak g\|_{L^2}$.
2. *(Non-constant complex shift and weighted $H^\ell$ bounds for $\mathcal M_1^{-1}$)* There exists a constant $\sigma_0 \in (0, \frac{1}{100\beta}]$ depending only on $d, \beta, \Vc$ (independent of $N, \alpha, k$) such that the following holds. Fix any $k \in \R^d\setminus\{0\}$, any $\nu \in \Sp^{d-1}$ with $k\cdot\nu > 0$, and any $\theta \in (0, 1]$ (in particular $\theta = 1$, or $\theta = \min(1, |k'|/(2|k|), |k''|/(2|k|))$ in Section 5, or $\theta = \langle k'\rangle/\max(\langle k'\rangle, \langle k''\rangle)$). Set
$$
\phi(v_1) := \frac{\sigma_0\,\theta}{\langle k\rangle\langle v_1\rangle}, \qquad \Phi_w(v_1) := v_1 + w\,\phi(v_1)\,\nu \qquad (w \in Q := [-1,1] \times [-1,0]).
$$
Define the pulled-back operator $\widetilde{\mathcal M}_1^{(w)}$ on $L^2(\R^{2d}_{v_0,v_1})$ by
$$
\widetilde{\mathcal M}_1^{(w)} := \zeta_w - \tfrac{1}{N}\operatorname{div}_{v_0}\big(\mathcal A^{\mathrm{mod}}(\zeta_w, v_0)\nabla_{v_0}\big) - \tfrac{1}{N}(J_w\nabla_{v_1})\cdot\big(\mathcal A^{\mathrm{mod}}(\zeta_w, \Phi_w(v_1)) J_w\nabla_{v_1}\big),
$$
where $\zeta_w := \frac{\lambda}{N} + ik\cdot(\Phi_w(v_1) - v_0)$ and $J_w(v_1) := (D_{v_1}\Phi_w(v_1)^T)^{-1} = \Id - \frac{w(\nabla\phi)\otimes\nu}{1 + w(\nu\cdot\nabla\phi)}$. Then:
- *(i) Uniform coercivity and holomorphy:* For all $w \in Q$, $v_0, v_1 \in \R^d$, $\Re\zeta_w = \frac{1}{N} - (\Im w)\phi(v_1)(k\cdot\nu) \ge \frac{1}{N}$, and
$$
\Re_{\mathrm{sym}}\big(J_w^T \mathcal A^{\mathrm{mod}}(\zeta_w, \Phi_w(v_1)) J_w\big) \ge \tfrac{1}{4} A_0(v_1) \ge \tfrac{c_0}{4}\langle v_1\rangle^{-3}\Id,
\qquad
\Re_{\mathrm{sym}}\mathcal A^{\mathrm{mod}}(\zeta_w, v_0) \ge \tfrac{1}{2} A_0(v_0) \ge \tfrac{c_0}{2}\langle v_0\rangle^{-3}\Id.
\tag{19}
$$
  The operators $\widetilde{\mathcal M}_1^{(w)}$ form a holomorphic family of type (B) (Kato) on the $w$-independent form domain $\{u \in L^2(\R^{2d}) : \sum_{j=0}^1 \int (A_0(v_j)\nabla_{v_j} u)\cdot\overline{\nabla_{v_j} u} < \infty\}$, with $(\widetilde{\mathcal M}_1^{(w)})^{-1}$ holomorphic on $\operatorname{int}(Q)$ and strongly continuous on $Q$.
- *(ii) Deformed weighted $H^\ell$ bound:* Set $\lambda_k := \frac{\sigma_0\,\theta\,(k\cdot\nu)}{\langle k\rangle} > 0$. For $\ell \in \{0, 1, 2, 3\}$, any $p \ge 0$, any $|k| \le N^{1/4}$, and any $w \in Q$ with $\Im w = -1$ (writing $\tilde h_w = (\widetilde{\mathcal M}_1^{(w)})^{-1} g$, $\nabla = (\nabla_{v_0}, \nabla_{v_1})$, and $\langle v\rangle = (1 + |v_0|^2 + |v_1|^2)^{1/2}$):
$$
\|\langle v\rangle^p \nabla^\ell \tilde h_w\|_{L^2} \lesssim_{p,\ell} \langle k\rangle^{C_\ell} M_N^{(\ell-1)_+} \sum_{s=0}^\ell \lambda_k^{-1-(\ell-s)} |k|^{\ell-s} \|\langle v\rangle^{p + 2(\ell-s) + 2} \nabla^s g\|_{L^2}.
\tag{20}
$$
  (Note: for $\ell \le 3$, the $M_N^{(\ell-1)_+}$ factor comes only from $r \ge 2$ derivatives of $p_N(\zeta_w)$; for $r = 0, 1$ there is no $M_N$ loss.)
- *(iii) Undeformed exponential-weight $H^\ell$ bound:* At $w = 0$ (i.e., $h = \mathcal M_1^{-1} g$), for **all** $k \in \R^d$ and **all** $0 \le \ell \le \ell_{\max} + 1 = 103$,
$$
\|e^{\eta\langle v\rangle}\nabla^\ell h\|_{L^2} \lesssim_\ell N^{\ell+1} \langle k\rangle^{C_\ell} \|e^{\eta\langle v\rangle}\langle\nabla\rangle^\ell g\|_{L^2}.
\tag{21}
$$

*Proof.*
1. For $g_0$, set $w_\varepsilon(v) = \exp(\frac{\eta\langle v\rangle}{1+\varepsilon\langle v\rangle})$ ($\varepsilon > 0$), which satisfies $|\nabla w_\varepsilon| \le \eta w_\varepsilon$ uniformly in $\varepsilon$. Multiply $\lambda\Lc g_0^\delta - \operatorname{div}(A_0\nabla\Lc g_0^\delta) = \mathfrak g$ (with $\delta(-\triangle)$ regularization as in Theorem 1) by $w_\varepsilon^2\overline{\Lc g_0^\delta}$ and take the real part: for $u = w_\varepsilon \Lc g_0^\delta$, the cross term $2\Re\langle \frac{\nabla w_\varepsilon}{w_\varepsilon} u, A_0\nabla u\rangle$ is bounded by $\frac{1}{2}\langle\nabla u, A_0\nabla u\rangle + 2\eta^2 C_0 \|u\|^2$ (since $A_0$ is real symmetric and $\|A_0\| \le C_0$). Taking $\eta \le (4C_0)^{-1/2}$ absorbs $2\eta^2 C_0\|u\|^2$ into $\|u\|^2$. For $\ell \ge 1$, apply $\nabla^\ell$, multiply by $w_\varepsilon$, and use (8) to absorb $\nabla^{\ell+1}$ into $\frac{1}{2}\langle\nabla u_\ell, A_0\nabla u_\ell\rangle$. Pass $\delta \to 0^+$ then $\varepsilon \to 0^+$.

2. *(i) Coercivity:* Set $z_1 = \Phi_w(v_1) = v_1 + w\phi(v_1)\nu$. Since $|w| \le \sqrt{2}$, $|z_1 - v_1| \le \sqrt{2}\sigma_0\langle v_1\rangle^{-1}$ and $|\nabla\phi(v_1)| \le \sigma_0\langle k\rangle^{-1}\langle v_1\rangle^{-2}$. Thus $\|J_w - \Id\| \le 2\sqrt{2}\sigma_0\langle v_1\rangle^{-2}$ (for $\sigma_0 \le \frac{1}{4}$). Since $|\Re(z_1^2) - |v_1|^2| \le 4\sigma_0$ and $|\Im(z_1^2)| \le 4\sigma_0$ (as $|v_1|\phi \le \sigma_0$),
$$
\Re((z_1^2)^2) = (\Re z_1^2)^2 - (\Im z_1^2)^2 \ge (|v_1|^2 - 4\sigma_0)^2 - 16\sigma_0^2 \ge \tfrac{1}{2}|v_1|^4 - 32\sigma_0^2,
$$
so $|e^{-\mu_N(z_1^2)^2}| \le 2 e^{-\frac{1}{2}\mu_N|v_1|^4}$. Combining (11), (15), and (17), for any $\xi \in \C^d$:
$$
|\xi^*\Re_{\mathrm{sym}}(p_N(\zeta_w) e^{-\mu_N(z_1^2)^2} B(z_1))\xi|
\le \tfrac{1}{2M_N}\cdot 2\Big(\tfrac{1}{8}M_N + C\sigma_0\mu_N^{-1/4}\Big)(\xi^* A_0(v_1)\xi) \le \tfrac{1}{4}\xi^* A_0(v_1)\xi
$$
for $\sigma_0$ sufficiently small (since $\mu_N^{-1/4} \le M_N/C_B$). Also (11) gives $\Re_{\mathrm{sym}} A_0(z_1) \ge (1 - C\sigma_0)A_0(v_1) \ge \frac{3}{4}A_0(v_1)$. Hence $\Re_{\mathrm{sym}}\mathcal A^{\mathrm{mod}}(\zeta_w, z_1) \ge \frac{1}{2}A_0(v_1)$. Finally, $\|\mathcal A^{\mathrm{mod}}(\zeta_w, z_1)\| \le C\langle v_1\rangle^{-1}$ and $\|J_w - \Id\| \le 4\sigma_0\langle v_1\rangle^{-2}$ yield $\|(J_w^T \mathcal A^{\mathrm{mod}} J_w - \mathcal A^{\mathrm{mod}})\| \le C'\sigma_0\langle v_1\rangle^{-3} \le \frac{c_0}{4}\langle v_1\rangle^{-3} \le \frac{1}{4}A_0(v_1)$ for $\sigma_0$ small enough, establishing (19). Integrating by parts,
$$
-\tfrac{1}{N}(J_w\nabla_{v_1})\cdot(\mathcal A^{\mathrm{mod}} J_w\nabla_{v_1}\tilde h) = -\tfrac{1}{N}\operatorname{div}_{v_1}(M_w\nabla_{v_1}\tilde h) + \tfrac{1}{N} b_w\cdot\nabla_{v_1}\tilde h,
$$
where $M_w := J_w^T\mathcal A^{\mathrm{mod}} J_w$ and $(b_w)_d := (\partial_b (J_w)_{ab})\mathcal A^{\mathrm{mod}}_{ac}(J_w)_{cd}$ satisfies $|b_w| \le C\sigma_0\langle v_1\rangle^{-4}$. Thus $\frac{1}{N}|b_w\cdot\nabla_{v_1}\tilde h||\tilde h| \le \frac{c_0}{16N}\langle v_1\rangle^{-3}|\nabla_{v_1}\tilde h|^2 + \frac{C\sigma_0^2}{N}\langle v_1\rangle^{-5}|\tilde h|^2$, absorbed by (19) and $\frac{1}{N}|\tilde h|^2$ for small $\sigma_0$. The form domain $V$ is independent of $w$ since $\Re_{\mathrm{sym}} M_w \asymp A_0(v_1)$, and $w \mapsto \widetilde{\mathcal M}_1^{(w)} - \widetilde{\mathcal M}_1^{(w_0)}$ is holomorphic in $\mathcal L(V, V^*)$ on $\operatorname{int}(Q)$ and continuous on $Q$; hence $(\widetilde{\mathcal M}_1^{(w)})^{-1}$ is holomorphic on $\operatorname{int}(Q)$ and strongly continuous on $Q$ (Lax–Milgram + Kato's theorem).

*(ii) Weighted $H^\ell$ bound at $\Im w = -1$:* Write the weight $W_p(v) := (K_p + |v_0|^2 + |v_1|^2)^{p/2}$ with $K_p := (1 + 100 C p^2)^2$ sufficiently large (so $\sup_{t \ge 0} p^2 t^2 \langle t\rangle^{-1}/(K_p + t^2) \le \frac{1}{200C}$). Note $\Re\zeta_w = \frac{1}{N} + \lambda_k\langle v_1\rangle^{-1} \ge \frac{1}{N} + \lambda_k\langle v\rangle^{-1}$ (and note $\sigma_0 \le \min(1, \frac{1}{100\beta})$, hence $|k|/\lambda_k = \langle k\rangle/(\sigma_0\theta\hat k\cdot\nu) \ge 1$ for all $k \ne 0$).
- *Base case $\ell = 0$:* Test $\widetilde{\mathcal M}_1^{(w)}\tilde h_w = g$ with $W_p^2 \overline{\tilde h_w}$ and take the real part. The commutator of $W_p^2$ with $-\frac{1}{N}\operatorname{div}_{v_j}(M_{w,j}\nabla_{v_j})$ is bounded using Cauchy-Schwarz on $A_0(v_j)$ (for the $A_0$ part, since $\nabla_{v_j}(W_p^2) = 2p v_j W_p^{2-2/p}$ gives $\frac{Cp^2}{N} W_p^{2-4/p} |v_j|^2 \langle v_j\rangle^{-1} |\tilde h_w|^2 \le \frac{1}{4N} W_p^2 |\tilde h_w|^2$ for large $K_p$) and using $|\hat v_j\cdot B(z_j)\xi| \le C\langle v_j\rangle^{-2}\log(2+|v_j|)|\xi|$ (from Lemma 2, items 3 and 5: since $\langle v_j\rangle^{-2}\log(2+|v_j|) \le C\langle v_j\rangle^{-3/2}$, Young's inequality against $\frac{c_0}{16N} W_p^2 \langle v_j\rangle^{-3}|\nabla_{v_j}\tilde h_w|^2$ leaves $\frac{C'p^2}{N} W_p^{2-4/p}|\tilde h_w|^2 \le \frac{1}{4N} W_p^2|\tilde h_w|^2$!). This yields
$$
\tfrac{1}{2N}\|W_p\tilde h_w\|^2 + \lambda_k\|W_p\langle v_1\rangle^{-1/2}\tilde h_w\|^2 + \tfrac{c_0}{8N}\sum_{j=0}^1 \|W_p\langle v_j\rangle^{-3/2}\nabla_{v_j}\tilde h_w\|^2 \le \Re\langle W_p^2\tilde h_w, g\rangle.
$$
Applying Cauchy-Schwarz and Young's inequality to $\langle W_p\langle v_1\rangle^{-1/2}\tilde h_w, W_p\langle v_1\rangle^{1/2} g\rangle$ gives $\|W_p\langle v_1\rangle^{-1/2}\tilde h_w\| \lesssim \lambda_k^{-1}\|W_p\langle v_1\rangle^{1/2} g\|$, and shifting $p \mapsto p + 1$ (since $\langle v\rangle^p \le C_p W_{p+1}\langle v_1\rangle^{-1/2}$ and $\langle v_1\rangle^{1/2} W_{p+1} \le C_p \langle v\rangle^{p+2}$) gives (20) for $\ell = 0$.
- *Inductive step $1 \le \ell \le 3$:* Apply $\nabla^\ell$ to $\widetilde{\mathcal M}_1^{(w)}\tilde h_w = g$ and test with $W_p^2 \overline{\nabla^\ell\tilde h_w}$, taking the real part (regularized by finite difference quotients to ensure $\nabla^\ell\tilde h_w$ belongs to the form domain).
  1. Transport commutator: $|\nabla^\ell \zeta_w| \le C_\ell |k|$ for all $\ell \ge 1$ (since $|\nabla_{v_1}^m\phi| \le C_m\sigma_0\langle k\rangle^{-1}\langle v_1\rangle^{-1-m}$), giving
     $$
     C_\ell |k| \|W_p\langle v_1\rangle^{-1/2}\nabla^\ell\tilde h_w\|\|W_p\langle v_1\rangle^{1/2}\nabla^{\ell-1}\tilde h_w\|
     \le \tfrac{\lambda_k}{8}\|W_p\langle v_1\rangle^{-1/2}\nabla^\ell\tilde h_w\|^2 + C_\ell'\tfrac{|k|^2}{\lambda_k}\|W_p\langle v_1\rangle^{1/2}\nabla^{\ell-1}\tilde h_w\|^2.
     $$
  2. Diffusion commutator $\frac{1}{N}\langle W_p^2\nabla_{v_j}\nabla^\ell\tilde h_w, (\nabla^r M_{w,j})\nabla_{v_j}\nabla^{\ell-r}\tilde h_w\rangle$ ($1 \le r \le \ell$):
     - Terms where $\nabla$ hits $J_w$ or $A_0(z_j)$: $|\nabla^r J_w| \le C_r\langle v_1\rangle^{-2-r}$ (times $|M_{w,j}| \le C\langle v_j\rangle^{-1}$ gives $\langle v_j\rangle^{-3}$), and $|\nabla^r A_0(z_j)| \le C_r\langle v_j\rangle^{-2}$ (since $\partial_{v_j} z_j = \Id + O(\sigma_0\langle v_j\rangle^{-2})$ and $|\nabla^m A_0(z_j)| \le C_m\langle v_j\rangle^{-2}$ for $m \ge 1$). For $r \ge 2$, Young's inequality absorbs $\langle v_j\rangle^{-3/2}\nabla_{v_j}\nabla^\ell\tilde h_w$ into $\frac{c_0}{32N}\|W_p\langle v_j\rangle^{-3/2}\nabla_{v_j}\nabla^\ell\tilde h_w\|^2$ and leaves $\frac{C_r}{N}\|W_p\nabla^{\ell+1-r}\tilde h_w\|^2$. For $r = 1$, because $A_0(z_j)$ and $J_w$ depend only on $v_j$, the outer derivative must be $\nabla_{v_j}$ (otherwise it vanishes), matching the inner $\nabla_{v_j}$ identically; Young's inequality yields $\frac{C}{N}\|W_p\langle v_j\rangle^{-1/2}\nabla_{v_j}\nabla^{\ell-1}\tilde h_w\|^2$, which integrating by parts once in $v_j$ bounds by
     $$
     \|W_p\langle v_j\rangle^{-1/2}\nabla_{v_j}\nabla^{\ell-1}\tilde h_w\|^2 \le \|W_p\langle v_j\rangle^{-3/2}\nabla_{v_j}^2\nabla^{\ell-1}\tilde h_w\|\,\|W_p\langle v_j\rangle^{1/2}\nabla^{\ell-1}\tilde h_w\| + C_p \|W_p\nabla^{\ell-1}\tilde h_w\|^2,
     $$
     absorbing the first factor into $\frac{c_0}{32N}\|W_p\langle v_j\rangle^{-3/2}\nabla_{v_j}\nabla^\ell\tilde h_w\|^2$ and leaving $\frac{C_p'}{N}\|W_p\langle v_j\rangle^{1/2}\nabla^{\ell-1}\tilde h_w\|^2$.
     - Terms where $\nabla$ hits $p_N(\zeta_w) e^{-\mu_N(z_j^2)^2} B(z_j)$ (always splitting derivatives on $p_N(\zeta_w)$, which carry a factor of $|k|$, from derivatives on $e^{-\mu_N(z_j^2)^2} B(z_j)$, which carry $|p_N(\zeta_w)| \le (2M_N)^{-1}$ and need no $|k|$ or $\lambda_k$ loss):
       - For $r = 1$, derivative on $p_N(\zeta_w)$: $|(\nabla p_N(\zeta_w)) e^{-\mu_N(z_j^2)^2} B(z_j)| \le C |k|\langle v_j\rangle^{-1} e^{-\frac{1}{2}\mu_N|v_j|^4}$ (no $M_N$ loss!). Young's inequality against $\frac{c_0}{64N}\|W_p\langle v_j\rangle^{-3/2}\nabla_{v_j}\nabla^\ell\tilde h_w\|^2$ leaves $\frac{C|k|^2}{N}\|W_p\langle v_j\rangle^{1/2} e^{-\frac{1}{2}\mu_N|v_j|^4}\nabla_{v_j}\nabla^{\ell-1}\tilde h_w\|^2$. Integrating by parts in $v_j$ (moving $\nabla_{v_j}$ onto $\nabla_{v_j}\nabla^{\ell-1}\tilde h_w$ to form $\nabla_{v_j}^2\nabla^{\ell-1}\tilde h_w \in \nabla^{\ell+1}\tilde h_w$) and using Young's inequality again gives
       $$
       \tfrac{c_0}{64N}\|W_p\langle v_j\rangle^{-3/2}\nabla_{v_j}\nabla^\ell\tilde h_w\|^2 + \tfrac{C'|k|^4}{N}\|W_p\langle v_j\rangle^{5/2} e^{-\mu_N|v_j|^4}\nabla^{\ell-1}\tilde h_w\|^2.
       $$
       Since $\sup_{v_j}\langle v_j\rangle^{5/2} e^{-\mu_N|v_j|^4} \le C\mu_N^{-5/8} = C N^{5/32}$, the second term is $\le \frac{C''|k|^4 N^{5/16}}{N}\|W_p\nabla^{\ell-1}\tilde h_w\|^2$. Dividing by $\lambda_k$ and taking the square root yields $\frac{C'''|k|^2 N^{5/32}}{\sqrt{N\lambda_k}}\|W_p\nabla^{\ell-1}\tilde h_w\|$. For **all** $0 < |k| \le N^{1/4}$ and $\lambda_k \le \sigma_0 \le 1$, we have $\frac{|k|\sqrt{\lambda_k} N^{5/32}}{\sqrt{N}} \le N^{1/4 + 5/32 - 1/2} = N^{-3/32} \le 1$, so this term is strictly dominated by the transport term $\frac{|k|}{\lambda_k}\|W_p\langle v_1\rangle^{1/2}\nabla^{\ell-1}\tilde h_w\|$.
       - For $r = 1$, derivative on $e^{-\mu_N(z_j^2)^2} B(z_j)$: using Lemma 2(5), $|\nabla B(z_j)| \le C\langle v_j\rangle^{-2}$ and $|\nabla e^{-\mu_N(z_j^2)^2}||B(z_j)| \le C\mu_N\langle v_j\rangle^2 e^{-\frac{1}{2}\mu_N|v_j|^4}$, multiplied by $|p_N(\zeta_w)| \le (2M_N)^{-1}$. Dividing by $\langle v_j\rangle^{-3/2}$ gives $\le C M_N^{-1}(1 + \mu_N\langle v_j\rangle^{7/2} e^{-\frac{1}{2}\mu_N|v_j|^4}) \le C M_N^{-1}(1 + \mu_N^{1/8}) \le C M_N^{-1}$, so Young's inequality against $\frac{c_0}{64N}\|W_p\langle v_j\rangle^{-3/2}\nabla_{v_j}\nabla^\ell\tilde h_w\|^2$ leaves $\frac{C'}{N M_N^2}\|W_p\nabla^\ell\tilde h_w\|^2$, absorbed directly into the LHS $\frac{1}{2N}\|W_p\nabla^\ell\tilde h_w\|^2$ for large $N$!
       - For $r \ge 2$ with $m = 0$ derivatives on $p_N(\zeta_w)$: $|p_N(\zeta_w)||\nabla^r(e^{-\mu_N(z_j^2)^2} B(z_j))| \le C_r M_N^{-1}\langle v_j\rangle^{-1} e^{-\frac{1}{2}\mu_N|v_j|^4}$ (as $\mu_N^{a/4} \le 1$). Dividing by $\langle v_j\rangle^{-3/2}$ gives $\le C_r M_N^{-1}\mu_N^{-1/8} = C_r N^{-1/32}(\log(2+N))^{-1} \ll 1$; dividing by $\frac{1}{N}$ (not $\lambda_k$) yields $C_r N^{-1/32}\|W_p\nabla^{\ell+1-r}\tilde h_w\| \le C_r N^{-1/32}(|k|/\lambda_k)^{r-1}\|W_p\nabla^{\ell+1-r}\tilde h_w\|$ (since $|k|/\lambda_k \ge 1$).
       - For $r \ge 2$ with $m \ge 1$ derivatives on $p_N(\zeta_w)$: since $|\nabla^s\zeta_w| \le C_s|k|$ for all $s \ge 1$, we have $|\nabla^m(p_N(\zeta_w))| \le C_m |k|\langle k\rangle^{m-1} M_N^{m-1}$, yielding $\frac{C_r'|k|^2\langle k\rangle^{2(m-1)} M_N^{2(m-1)}\mu_N^{-1/4}}{N}\|W_p\nabla^{\ell+1-r}\tilde h_w\|^2$. Dividing by $\lambda_k$ and taking the square root yields $C_r''\langle k\rangle^{r-1} M_N^{r-1}\frac{|k|}{\lambda_k}(N^{-15/32}\lambda_k^{1/2})\|W_p\nabla^{\ell+1-r}\tilde h_w\| \le C_r''\langle k\rangle^{r-1} M_N^{r-1}(|k|/\lambda_k)^{r-1}\|W_p\nabla^{\ell+1-r}\tilde h_w\|$ for all $0 < |k| \le N^{1/4}$!
     - Lower-order drift commutator $\frac{1}{N}\nabla^\ell(b_w\cdot\nabla_{v_1}\tilde h_w)$: since $|\partial_b(J_w)_{ab}| \le C\sigma_0\langle v_1\rangle^{-3}$, the same split shows every $r$-th derivative either carries $|k|$ (with $\langle k\rangle^{r-1} M_N^{r-1}$) or carries $M_N^{-1}$, strictly dominated by the terms above (and for $r = 0$, $\frac{C\sigma_0}{N}\|W_p\langle v_1\rangle^{-4}\nabla_{v_1}\tilde h_w\|$ is absorbed at $\ell = 0$ and for $\ell \ge 1$ gives $\min((N\lambda_k)^{-1/2}, 1) \le 1 \le |k|/\lambda_k$).
  Iterating for $\ell = 1, 2, 3$ (with weight shift $p \mapsto p + 1$ at each step, and converting $\|W_p\langle v_1\rangle^{-1/2}\nabla^\ell\tilde h_w\|$ back to $\|\langle v\rangle^p\nabla^\ell\tilde h_w\|$ at the end) yields (20).

*(iii) Undeformed exponential-weight bound:* At $w = 0$, repeat the proof of (ii) with the bounded approximating weight $w_\varepsilon(v) = \exp(\frac{\eta\langle v\rangle}{1+\varepsilon\langle v\rangle})$ ($\eta > 0$ small, also taking $\eta \le \beta/4$) and keep $\frac{1}{N}\|w_\varepsilon\nabla^\ell h\|^2$ on the LHS (no $\lambda_k$). For $r = 1$, integrating by parts in $v_j$ (for $j=0$, only $\nabla_{v_0}$ hits $A_0(v_0)$ and $\nabla_{v_0}$ matches the outer derivative; similarly for $j=1$ and the $p_N(\zeta)e^{-\mu_N|v_j|^4}B(v_j)$ term) and applying Young's inequality produces $\frac{C\langle k\rangle^4 N^{5/16}}{N}\|w_\varepsilon\nabla^{\ell-1} h\|^2$; multiplying by $N$ and taking the square root yields
$$
\|w_\varepsilon\nabla^\ell h\| \lesssim_\ell N\|w_\varepsilon\nabla^\ell g\| + N\langle k\rangle\|w_\varepsilon\nabla^{\ell-1} h\| + \langle k\rangle^2 N^{5/32}\|w_\varepsilon\nabla^{\ell-1} h\| + \sum_{r=2}^\ell \langle k\rangle^r M_N^{r-1} N^{1/32}\|w_\varepsilon\nabla^{\ell+1-r} h\|.
$$
By the induction hypothesis $\|w_\varepsilon\nabla^s h\| \lesssim_s N^{s+1}\langle k\rangle^{C_s}\|w_\varepsilon\langle\nabla\rangle^s g\|$ for $s < \ell$, every $r \ge 2$ term scales as $M_N^{r-1} N^{1/32} N^{\ell+2-r} = N^{\ell + 2 - \frac{15}{16}r + \frac{1}{32}} (\log(2+N))^{r-1} \ll N^{\ell+1}$ (since $2 - \frac{15}{16}r + \frac{1}{32} \le \frac{5}{32} < 1$ for all $r \ge 2$). Induction on $\ell \le 103$ and Fatou as $\varepsilon \to 0^+$ yield (21). $\square$

### Lemma 4 (Airy-type bound and exterior-region $K$-step expansion for $\mathcal M_1^{-1}$)
Let $\chi_v \in C^\infty_c(\R^d)$ satisfy $0 \le \chi_v \le 1$, $\chi_v = 1$ on $B(0, 1)$, and $\operatorname{supp}\chi_v \subset B(0, 2)$. Set $R_N := \frac{200}{\eta}\log(2+N)$, $\chi_R(v_0, v_1) := \chi_v(v_0/R_N)\chi_v(v_1/R_N)$, and $\chi_{2R}(v_0, v_1) := \chi_v(v_0/(2R_N))\chi_v(v_1/(2R_N))$. Let $h = \mathcal M_1^{-1} g$, $h_R := \chi_R h$, and $\mathcal M_1^R := \zeta + \frac{1}{N}\mathcal L_{\mathrm{mod}}^R$, where $\mathcal L_{\mathrm{mod}}^R := -\sum_{j=0}^1 \operatorname{div}_{v_j}\big((\mathcal A^{\mathrm{mod}}(\zeta, v_j) + (1 - \chi_{2R})\Id)\nabla_{v_j}\big)$. Then $\mathcal M_1^R h_R = g_R := \chi_R g + [\mathcal M_1, \chi_R] h$, and on $N^{-1/4} \le |k| \le N^{1/1000}$ (for all $N$ sufficiently large depending on $d,\beta,\Vc$):
1. *(Uniform Airy-type bounds on $h_R$)* Setting $\kappa_R := \frac{c_0}{2}(1 + 16R_N^2)^{-3/2} \asymp (\log(2+N))^{-3}$, we have for all $0 \le \ell \le \ell_{\max} = 102$:
$$
\|h_R\|_{L^2} \lesssim \mathrm{poly}(\log(2+N))\,\langle k\rangle^C\big(N^{1/3}|k|^{-2/3}\|g_R\| + |k|^{-1}\|\nabla g_R\| + N^{-1/3}|k|^{-4/3}\|\nabla^2 g_R\| + N^{-1}|k|^{-2}\|g_R\|\big),
\tag{22}
$$
$$
\|\nabla^\ell h_R\|_{L^2} \lesssim_\ell \mathrm{poly}(\log(2+N))\,\langle k\rangle^{C_\ell} \Big(N^{\frac{\ell+1}{3}}|k|^{-2/3}\|g_R\| + \sum_{s=0}^{(\ell-1)\vee 2} N^{\frac{\ell+1-s}{3}}|k|^{-2}\|\langle\nabla\rangle^s g_R\|\Big).
\tag{23}
$$
2. *(Exterior $K$-step expansion on $\{|s| \ge \delta_N/2\}$)* Let $R_1 := \zeta^{-1} = (\frac{\lambda}{N} + ik\cdot(v_1-v_0))^{-1}$ and $K = 50$. On $\{|s| \ge \delta_N/2\}$ (where $\delta_N = N^{-7/24}$), we have the exact identity
$$
h_R = \sum_{j=0}^{K-1} \big(-\tfrac{1}{N} R_1 \mathcal L_{\mathrm{mod}}^R\big)^j R_1 g_R + \big(-\tfrac{1}{N} R_1 \mathcal L_{\mathrm{mod}}^R\big)^K h_R,
\tag{24}
$$
and the $K$-th remainder satisfies (for $N^{-1/4} \le |k| \le N^{1/1000}$):
$$
N^{-1/2} \|\nabla^2\big(-\tfrac{1}{N} R_1 \mathcal L_{\mathrm{mod}}^R\big)^K h_R\|_{L^2(|s| \ge \delta_N/2)} \lesssim \mathrm{poly}(\log(2+N))\,\langle k\rangle^{C_K} N^{-1/2}\|\langle\nabla\rangle^{2K+2} g_R\|_{L^2}.
\tag{25}
$$

*Proof.* Since $\chi_{2R} = 1$ on $\operatorname{supp}\chi_R \subset B(0, 2R_N)^2$, $\mathcal M_1^R h_R = \mathcal M_1 h_R = g_R$ identically. Moreover, $\Re_{\mathrm{sym}}(\mathcal A^{\mathrm{mod}}(\zeta, v_j) + (1-\chi_{2R})\Id) \ge \frac{1}{2}A_0(v_j) + (1-\chi_{2R})\Id \ge \kappa_R\Id$ globally on $\R^{2d}$ (check $|v_0|, |v_1| \le 4R_N$ vs $\max(|v_0|, |v_1|) > 4R_N$).
1. Follow Proposition 3.6 of arXiv:2511.10778 with $\tilde N := \kappa_R^{-1} N$.
   - *Step 1 (energy recursion for $\nabla^\ell h_R$):* At $\ell = 0$, $\|\nabla h_R\| \le \tilde N^{1/2}\|h_R\|^{1/2}\|g_R\|^{1/2}$. For $\ell \ge 1$, testing $\nabla^\ell(\mathcal M_1^R h_R) = \nabla^\ell g_R$ with $\nabla^\ell h_R$ gives
     $$
     \tfrac{1}{N}\|\nabla^\ell h_R\|^2 + \tfrac{\kappa_R}{N}\|\nabla^{\ell+1} h_R\|^2 \le \|\nabla^\ell h_R\|\big(\|\nabla^\ell g_R\| + \ell|k|\|\nabla^{\ell-1} h_R\|\big) + \tfrac{C_\ell}{N}\sum_{r=1}^\ell \|\nabla^{\ell+1} h_R\|\,\langle k\rangle^r M_N^{(r-1)_+}\|\nabla^{\ell+1-r} h_R\|.
     $$
     For $r = 1$, there is no $M_N$ loss: Young's inequality gives $\frac{C\kappa_R^{-1}\langle k\rangle^2}{N}\|\nabla^\ell h_R\|^2$, which by Gagliardo-Nirenberg interpolation $\|\nabla^\ell h_R\|^2 \le \|\nabla^{\ell+1} h_R\|\|\nabla^{\ell-1} h_R\|$ is bounded by $\frac{\kappa_R}{10N}\|\nabla^{\ell+1} h_R\|^2 + \frac{C'\kappa_R^{-3}\langle k\rangle^4}{N}\|\nabla^{\ell-1} h_R\|^2$. For $r \ge 2$, Young's inequality gives $\frac{C_r\kappa_R^{-1}\langle k\rangle^{2r} M_N^{2r-2}}{N}\|\nabla^{\ell+1-r} h_R\|^2$. Setting $\Lambda := \tilde N |k|\langle k\rangle^{-3} \ge N^{0.74}$ (for $N^{-1/4} \le |k| \le N^{1/1000}$ and large $N$), $A_\ell := \Lambda^{-\ell/3}\sum_{s=0}^\ell \langle k\rangle^{-s}\|\nabla^s h_R\|$, and $B_\ell := \Lambda^{-\ell/3}\sum_{s=0}^\ell \langle k\rangle^{-s}\|\nabla^s g_R\|$, the $r=1$ term contributes $\Lambda^{-2/3}\kappa_R^{-2} A_{\ell-1} \ll A_{\ell-1}$ and the $r \ge 2$ terms contribute $\Lambda^{-r/3}\kappa_R^{-1} M_N^{r-1} A_{\ell+1-r} \ll A_{\ell+1-r}$ (since $M_N \le C N^{1/16}\log(2+N)$ and $0.246 r - \frac{r-1}{16} > 0.18 r + \frac{1}{16}$ for all $r \ge 2$). The remaining transport and source terms match arXiv:2511.10778 Step 1 verbatim (with $\tilde N$ in place of $N$), giving
     $$
     \|\nabla^\ell h_R\| \lesssim_\ell \kappa_R^{-\ell/3} N^{\ell/3} \langle k\rangle^\ell \|h_R\| + |k|^{-1/3}\langle k\rangle^{\ell-1}\sum_{s=0}^{\ell-1} \kappa_R^{-\frac{\ell+1-s}{3}} N^{\frac{\ell+1-s}{3}} \|\langle\nabla\rangle^s g_R\|.
     \tag{26}
     $$
   - *Steps 2–3 (Hilbert-transform bilinear estimate):* Rewrite $h_R = R_1 g_R - \frac{1}{N} R_1 \mathcal L_{\mathrm{mod}}^R h_R$ and apply Lemma 3.5 (arXiv:2511.10778, `lem:Hil`) in $v_1$ (shifted by $v_0 - \frac{\alpha}{N|k|}\hat k$) and integrate over $v_0$ via Cauchy-Schwarz:
     $$
     \|h_R\|^2 \lesssim |k|^{-1}\big(\|\nabla h_R\|\|g_R\| + \|h_R\|\|\langle\nabla\rangle g_R\|\big) + N^{-1}|k|^{-1}\|\nabla h_R\|\|\mathcal L_{\mathrm{mod}}^R h_R\| + N^{-1}|k|^{-1}\|h_R\|\|\langle\nabla\rangle\mathcal L_{\mathrm{mod}}^R h_R\|.
     $$
     Here $\|\mathcal L_{\mathrm{mod}}^R h_R\| \lesssim \|\nabla^2 h_R\| + \langle k\rangle\|\nabla h_R\|$ and $\|\langle\nabla\rangle\mathcal L_{\mathrm{mod}}^R h_R\| \lesssim \|\nabla^3 h_R\| + \langle k\rangle\|\nabla^2 h_R\| + \langle k\rangle^2 M_N\|\nabla h_R\|$. Substituting the explicit $\ell = 1, 2, 3$ bounds from Step 1 (which equal those in arXiv:2511.10778 with $\tilde N$ in place of $N$, plus the extra terms $\kappa_R^{-2}\langle k\rangle^2\|h_R\|$ in $\nabla^2 h_R$ and $\kappa_R^{-2}\langle k\rangle^2\|\nabla h_R\| + \kappa_R^{-1}\langle k\rangle^2 M_N\|\nabla h_R\|$ in $\nabla^3 h_R$):
     - All 14 standard terms yield (22) by the exact Young inequalities of arXiv:2511.10778 Step 3 (with $\kappa_R^{-C} = \mathrm{poly}(\log(2+N))$ and absorbing $\langle k\rangle^4$ into $\langle k\rangle^C$).
     - The extra terms yield: (a) $\kappa_R^{-5/2} N^{-1/2}|k|^{-1}\langle k\rangle^2\|h_R\|^{3/2}\|g_R\|^{1/2} \le \epsilon\|h_R\|^2 + C\kappa_R^{-10} N^{-2}|k|^{-4}\langle k\rangle^8\|g_R\|^2$ (and $N^{-1}|k|^{-2}\langle k\rangle^4 \le N^{-1/2+0.004} \ll 1$ on $N^{-1/4} \le |k| \le N^{1/1000}$); (b) $\kappa_R^{-1} N^{-1} M_N |k|^{-1}\langle k\rangle^2\tilde N^{1/2}\|h_R\|^{3/2}\|g_R\|^{1/2}$ from the $\ell = 2, r = 2$ term in $\nabla^3 h_R$ (same scaling as (c) below); (c) $N^{-1}|k|^{-1}\langle k\rangle^2 M_N \tilde N^{1/2}\|h_R\|^{3/2}\|g_R\|^{1/2} \le \epsilon\|h_R\|^2 + C\kappa_R^{-2} N^{-2} M_N^4 |k|^{-4}\langle k\rangle^8\|g_R\|^2$ (and $N^{-2} M_N^4 |k|^{-4}\langle k\rangle^8 \le N^{-3/4+0.008}\log^4 N \ll 1$); and (d) the $\kappa_R^{-2}\langle k\rangle^2\|h_R\|$ term in $\nabla^2 h_R$ fed into $\nabla^3 h_R$'s $r = 0$ terms yields $N^{-2}|k|^{-4}\langle k\rangle^8\|g_R\|^2$ (from $|k|^{1/2}\|\nabla h_R\|^{1/2}$ via Young $(8/7, 8)$) and $N^{-2}|k|^{-4}\langle k\rangle^4\|\nabla^2 g_R\|^2$ (from $\|\nabla^2 g_R\|^{1/2}$), both strictly smaller than $N^{-1}|k|^{-2}\|g_R\|$ and $N^{-1/3}|k|^{-4/3}\|\nabla^2 g_R\|$.
     Combining (22) with (26) gives (23).

2. Identity (24) is $K$-fold iteration of $h_R = R_1 g_R - \frac{1}{N} R_1 \mathcal L_{\mathrm{mod}}^R h_R$. On $\{|s| \ge \delta_N/2\}$, $|R_1| \le |s|^{-1} \le 2\delta_N^{-1}$, so $|\nabla^m R_1| \le m!(2|k|/\delta_N)^m (2/\delta_N)$ and $|\nabla^m \mathcal A^{\mathrm{mod},R}| \le C_m\langle k\rangle^m M_N^{(m-1)_+}$. Since on $N^{-1/4} \le |k| \le N^{1/1000}$ we have $\delta_N^{-1} = N^{7/24} < N^{1/3}$ and $M_N \le C N^{1/16}\log(2+N) < N^{1/3}$, every derivative in $\nabla^2(-\frac{1}{N} R_1 \mathcal L_{\mathrm{mod}}^R)^K h_R$ (total order $2K+2$, plus $K$ factors of $R_1$) costs at most $C\langle k\rangle N^{1/3}$. Using (23) for $\ell \le 2K+2 = 102$ (where $C_{102} \le 106$, giving total $\langle k\rangle^{106 + 102} = \langle k\rangle^{208} \le N^{0.208}$) and $|k|^{-2} \le N^{1/2}$:
$$
N^{-1/2}\|\nabla^2(-\tfrac{1}{N} R_1\mathcal L_{\mathrm{mod}}^R)^K h_R\|_{L^2(|s|\ge\delta_N/2)}
\lesssim \mathrm{poly}(\log(2+N))\,\langle k\rangle^{C_K} N^{-1/2}\Big(\tfrac{\langle k\rangle^2}{N\delta_N}\Big)^K N^{\frac{2K+3}{3}} |k|^{-2}\|\langle\nabla\rangle^{2K+2} g_R\|.
$$
The $N$-exponent (using $\langle k\rangle^{208} \le N^{0.208}$ and $|k|^{-2} \le N^{1/2}$) is
$$
-\tfrac{1}{2} - K + \tfrac{7}{24} K + \tfrac{2K}{3} + 1 + \tfrac{1}{2} + 0.208 = 1 - \tfrac{50}{24} + 0.208 = -\tfrac{13}{12} + 0.208 \approx -0.8753 < -\tfrac{1}{2}
$$
(even keeping an extra $\delta_N^{-1} = N^{7/24}$ gives $-\frac{19}{24} + 0.208 \approx -0.5837 < -\frac{1}{2}$), proving (25). *(Notice that the term $\delta_N^{-K} N^{2K/3}$ shrinks geometrically because $\frac{7}{24} + \frac{2}{3} - 1 = -\frac{1}{24}$ per step!)* $\square$


---

## 5. Proof of Theorem 2 ($m_0 = 2$, $\kappa = 0$, $d \ge 8$)

### 5.1. Ansatz, Exact Remainders, and Core Verification

Fix $N \ge 1$ sufficiently large (for bounded $N$, the bound follows trivially from $\|g_0^{N,2}(\tau)\| \le \|\mathfrak g\|$ and $\|g_0(\tau)\| \le \|\mathfrak g\|$) and $\alpha \in \R$, $\lambda := 1 + i\alpha$. Define the ansatz $\tilde u(\alpha) := (\Lc g_0(\alpha), \Lc\tilde g_1^N(\alpha), \Lc\tilde g_2^{N,2}(\alpha))$ by
$$
\Lc\tilde g_1^N(\alpha) := \tfrac{i}{\sqrt{N}}\mathcal M_1^{-1}\hat S_1^-\Lc g_0(\alpha),
\qquad
\Lc\tilde g_2^{N,2}(\alpha) := \tfrac{i}{\sqrt{N}} R_2 \hat S_2^-\Lc\tilde g_1^N(\alpha),
\tag{27}
$$
where $R_2 := (\frac{\lambda}{N} + i\hat L_2)^{-1}$ and $\mathcal M_1 = R_1^{-1} + \frac{1}{N}\mathcal L_{\mathrm{mod}}$ is defined in (18) with parameters $\mu_N = N^{-1/4}$, $M_N = C_B N^{1/16}\log(2+N)$, $\delta_N = N^{-7/24}$, $K = 50$, $\ell_{\max} = 102$.

**Symmetry and domain verification for Lemma 1.** For a.e. $\alpha \in \R$, Lemma 3(1) gives $e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{\ell_{\max}+2}\Lc g_0(\alpha) \in L^2(\R^d)$. Writing $g(\alpha, k, v_0, v_1) := \hat S_{0,1}^{1,-}\Lc g_0(\alpha) = -\sqrt{M}(v_1)\,k\V(k)\cdot\nabla_{v_0}\Lc g_0(\alpha, v_0)$ (with $\eta \le \beta/4$), we have for all $0 \le \ell \le \ell_{\max} + 1$:
$$
\|e^{\eta\langle v\rangle}\langle\nabla\rangle^\ell g(\alpha)\|_k \lesssim_\ell |k|\,|\V(k)|\,\|e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{\ell+1}\Lc g_0(\alpha)\|_{L^2}.
\tag{28}
$$
By Lemma 3(iii) (21), $h := \mathcal M_1^{-1} g(\alpha)$ satisfies $\|e^{\eta\langle v\rangle}\nabla^\ell h\|_k \lesssim_\ell N^{\ell+1}\langle k\rangle^{C_\ell}|k|\,|\V(k)|\,\|e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{\ell+1}\Lc g_0(\alpha)\|_{L^2}$ for all $0 \le \ell \le 103$. Since $\V \in \mathcal S(\R^d)$ and $|v| \le C e^{\eta\langle v\rangle}$, we have $\Lc\tilde g_1^N(\alpha) \in H^{103}(\hat\Dd^2)$ and $\hat L_1 \Lc\tilde g_1^N(\alpha) \in L^2(\hat\Dd^2)$. Since $\hat S_2^-$ sums over all $(j,l) \in \{(0,1),(0,2),(1,2),(2,1)\}$, $\hat L_2$ is symmetric in $(\hat z_1, \hat z_2)$, $|R_2| \le N$, $|\nabla R_2| \le N^2|k_{[2]}|$, and $|i\hat L_2 R_2| = |1 - \frac{\lambda}{N} R_2| \le 1 + |\lambda|$, we have $\Lc\tilde g_2^{N,2}(\alpha) \in H^1(\hat\Dd^3) \cap L^2_{\mathrm{sym}}(\hat\Dd^3)$ and $\hat L_2 \Lc\tilde g_2^{N,2}(\alpha) \in L^2(\hat\Dd^3)$. Integration by parts against any $\varphi \in \mathcal C$ confirms $\langle (\bar\lambda - iH)\varphi, \tilde u(\alpha)\rangle = \langle \varphi, (\mathfrak g, 0, 0) - \Lc R^N(\alpha)\rangle$, where the remainders $\Lc R_m^N := \mathfrak g\mathds1_{m=0} - (\lambda + iH)\tilde u_m$ are:
- **$m = 2$:** $\Lc R_2^N = -N\big[R_2^{-1}(\frac{i}{\sqrt{N}} R_2 \hat S_2^-\Lc\tilde g_1^N) - \frac{i}{\sqrt{N}}\hat S_2^-\Lc\tilde g_1^N\big] \equiv 0$.
- **$m = 1$:** Using $-i\sqrt{N}\hat S_1^+\Lc\tilde g_2^{N,2} = \hat S_1^+ R_2 \hat S_2^-\Lc\tilde g_1^N$ and $N R_1^{-1}\Lc\tilde g_1^N - i\sqrt{N}\hat S_1^-\Lc g_0 = -\mathcal L_{\mathrm{mod}}\Lc\tilde g_1^N$,
  $$
  \Lc R_1^N = -\big(\mathcal L_{\mathrm{exact}} - \mathcal L_{\mathrm{mod}}\big)\Lc\tilde g_1^N - \mathcal K_1 \Lc\tilde g_1^N,
  \tag{29}
  $$
  where $\mathcal L_{\mathrm{exact}} := -\sum_{j=0}^1 \operatorname{div}_{v_j}(\mathcal A(N^{-1}, s, v_j)\nabla_{v_j})$ consists of the two diagonal terms $(a,j,l) \in \{(0,0,2),(1,1,2)\}$ of $\hat S_1^+ R_2 \hat S_2^-$, and $\mathcal K_1 := \hat S_1^+ R_2 \hat S_2^- - \mathcal L_{\mathrm{exact}}$ is the sum of the six off-diagonal terms $(a,j,l) \in \{(0,0,1),(1,0,1),(0,2,1),(1,2,1),(1,0,2),(0,1,2)\}$. (Check diagonal term $(0,0,2)$: $\sqrt{2}\cdot(-\frac{1}{\sqrt{2}}) = -1$, $k_0' = -k-k_2, k_1' = k, k_2' = k_2$, so $\hat L_2' = \hat L_1 + k_2\cdot(v_2-v_0)$ gives $\mathcal A(N^{-1}, s, v_0)$ identically; similarly $(1,1,2)$ gives $\mathcal A(N^{-1}, s, v_1)$.)
- **$m = 0$:** Using $-i\sqrt{N}\hat S_0^+\Lc\tilde g_1^N = \hat S_0^+\mathcal M_1^{-1}\hat S_1^-\Lc g_0 = \hat S_0^+ R_1\hat S_1^-\Lc g_0 - \frac{1}{N}\hat S_0^+ R_1\mathcal L_{\mathrm{mod}}\mathcal M_1^{-1}\hat S_1^-\Lc g_0$, $\hat S_0^+ R_1\hat S_1^-\Lc g_0 = -\operatorname{div}_{v_0}(A_0^N(\alpha, v_0)\nabla_{v_0}\Lc g_0)$, and $\lambda\Lc g_0 - \mathfrak g = \operatorname{div}_{v_0}(A_0(v_0)\nabla_{v_0}\Lc g_0)$,
  $$
  \Lc R_0^N = \operatorname{div}_{v_0}\big((A_0^N(\alpha, v_0) - A_0(v_0))\nabla_{v_0}\Lc g_0\big) + \tfrac{1}{N}\hat S_0^+ R_1\mathcal L_{\mathrm{mod}}\mathcal M_1^{-1}\hat S_1^-\Lc g_0.
  \tag{30}
  $$

For any $\mathfrak G \in C^\infty_c(\R^d)$, define the finite norm $E_{\mathfrak g} := \|e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{104}\mathfrak g\|_{L^2(\R^d)}$. (By Lemma 3(1), $\3 e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{104}\Lc g_0 \3 \lesssim E_{\mathfrak g}$, and by (3) the same holds with an extra $(1+|\alpha|)^{20}$ weight: since $\mathfrak g \in \mathcal S(\R^d)$ and $A_0 \in C^\infty_b$, iterating $(1+i\alpha)\Lc g_0 = \mathfrak g + \operatorname{div}(A_0\nabla\Lc g_0)$ yields $\3 (1+|\alpha|)^m e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^\ell \Lc g_0 \3 \lesssim_{m,\ell} \|e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{\ell+2m}\mathfrak g\|_{L^2} < \infty$ for all $m, \ell \ge 0$!)

---

### 5.2. Lemma 5 (Bound on the Padé-Landau discrepancy $\mathcal D$)

Let $\mathcal D := (\mathcal L_{\mathrm{exact}} - \mathcal L_{\mathrm{mod}})\Lc\tilde g_1^N = \frac{i}{\sqrt{N}}\sum_{j=0}^1 \mathcal D_j$, where $\mathcal D_j := -\operatorname{div}_{v_j}\big(\Delta\mathcal A_j\,\nabla_{v_j} h\big)$, $\Delta\mathcal A_j := \mathcal A(N^{-1}, s, v_j) - \mathcal A^{\mathrm{mod}}(\zeta, v_j)$, and $h := \mathcal M_1^{-1} g$. Then for $d \ge 8$:
$$
\3 \mathcal D \3 \lesssim_{\Vc,\beta,d,\mathfrak G} N^{-1/48}\,\mathrm{poly}(\log(2+N)).
\tag{31}
$$

*Proof.* First record the pointwise bounds on $\Delta\mathcal A_j$ and $\nabla_{v_j}\Delta\mathcal A_j$. Since $\zeta = N^{-1} + is$, we have
$$
\Delta\mathcal A_j = \big(\mathcal A(N^{-1}, s, v_j) - A_0(v_j) + is B(v_j)\big) + \big(p_N(\zeta) - \zeta\big)e^{-\mu_N|v_j|^4}B(v_j) + \tfrac{1}{N} e^{-\mu_N|v_j|^4}B(v_j) + is\big(e^{-\mu_N|v_j|^4} - 1\big)B(v_j).
$$
Notice $|p_N(\zeta) - \zeta| = \frac{2M_N|\zeta|^2}{|1+2M_N\zeta|} \le 2M_N|\zeta|^2 \le 4M_N(N^{-2} + s^2)$, and $|p_N'(\zeta) - 1| = \frac{|4M_N\zeta + 4M_N^2\zeta^2|}{|1+2M_N\zeta|^2} \le 6M_N|\zeta| \le 6M_N(N^{-1} + |s|)$ for all $s \in \R$ (check $2M_N|\zeta| \le 1$ vs $> 1$). Using (6), (7), $\|B\| + \|\nabla B\| \le C$, and $|1 - e^{-\mu_N|v_j|^4}| \le \mu_N|v_j|^4$, $|\nabla_{v_j} e^{-\mu_N|v_j|^4}| \le 4\mu_N|v_j|^3$:
- *On $\{|v| \le 2R_N\}$:*
  $$
  |\Delta\mathcal A_j| \le C\big(N^{-1} + M_N s^2 + \mu_N R_N^4 |s|\big),
  \qquad
  |\nabla_{v_j}\Delta\mathcal A_j| \le C\big(N^{-1} + M_N s^2 + \mu_N R_N^4 |s| + M_N |k|\,|s| + \mu_N R_N^4 |k| + M_N |k| N^{-1}\big).
  \tag{32}
  $$
- *Globally on $\R^{2d}$:* by (5), $|p_N(\zeta)| \le \min(|\zeta|, (2M_N)^{-1})$, and $|p_N'(\zeta)| \le 1$,
  $$
  |\Delta\mathcal A_j| \le C\min(1, N^{-1} + |s|),
  \qquad
  |\nabla_{v_j}\Delta\mathcal A_j| \le C\min(1 + |k|, N^{-1} + |s| + |k|).
  \tag{33}
  $$

Fix $\alpha \in \R$ and write $G(\alpha) := \|e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{104}\Lc g_0(\alpha)\|_{L^2}$. Split the $k$-integral into three regions:

1. **High frequency $\{|k| > N^{1/1000}\}$:** By (33), (21) at $\ell = 2$, and (28),
   $$
   N^{-1/2}\|\mathcal D_j(\alpha)\|_k \lesssim N^{-1/2}\langle k\rangle\|\langle\nabla\rangle^2 h\|_k \lesssim N^{5/2}\langle k\rangle^{C_2}|\V(k)|\,G(\alpha).
   $$
   Since $\V \in \mathcal S(\R^d)$, $\big(\int_{|k|>N^{1/1000}} \langle k\rangle^{2C_2}|\V(k)|^2\,d^*k\big)^{1/2} \lesssim N^{-10}$, giving $O(N^{-7.5} G(\alpha))$.

2. **Low frequency $\{|k| < N^{-1/4}\}$:** Split further into $|\alpha| > N^{1/4}$ and $|\alpha| \le N^{1/4}$.
   - For $|\alpha| > N^{1/4}$, (33) and (21) give $N^{-1/2}\|\mathcal D_j(\alpha)\|_{L^2_k} \lesssim N^{5/2} G(\alpha)$, and $\big(\int_{|\alpha|>N^{1/4}} G(\alpha)^2\,d^*\alpha\big)^{1/2} \le N^{-5}\3(1+|\alpha|)^{20} e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{104}\Lc g_0\3 \lesssim_{\mathfrak G} N^{-5}$, giving $O(N^{-5/2})$.
   - For $|\alpha| \le N^{1/4}$: on $\{|v| > R_N\}$, (33) and (21) give $N^{5/2} e^{-\eta R_N} G(\alpha) \lesssim N^{-197} G(\alpha)$ (since $e^{-\eta R_N} = (2+N)^{-200}$). On $\{|v| \le R_N\}$, we have $h = h_R := \chi_R h$ identically and $|s| \le N^{-3/4} + 2R_N |k|$, so (33) gives $|\Delta\mathcal A_j| + |\nabla_{v_j}\Delta\mathcal A_j| \le C R_N(N^{-3/4} + |k|)$. From $\mathcal M_1^R h_R = g_R := \chi_R g + [\mathcal M_1, \chi_R] h$ (with $\Re_{\mathrm{sym}}(\mathcal A^{\mathrm{mod}} + (1-\chi_{2R})\Id) \ge \kappa_R\Id$, $\kappa_R \asymp (\log(2+N))^{-3}$):
     - At $\ell = 0$: $\frac{1}{N}\|h_R\|^2 + \frac{\kappa_R}{N}\|\nabla h_R\|^2 \le \|h_R\|\|g_R\| \implies \|h_R\| \le N\|g_R\|$ and $\|\nabla h_R\| \le \kappa_R^{-1/2} N\|g_R\|$.
     - At $\ell = 1$: $\frac{\kappa_R}{N}\|\nabla^2 h_R\|^2 \le \|\nabla h_R\|(\|\nabla g_R\| + |k|\|h_R\|) + \frac{C}{N}\|\nabla^2 h_R\|\langle k\rangle\|\nabla h_R\|$ (no $M_N$ loss for $r = 1$!). Applying Young's inequality to the last term and plugging in the $\ell = 0$ bounds gives
       $$
       \|\nabla^2 h_R\|_k \lesssim \kappa_R^{-3/2} N\big(1 + N^{1/2}|k|^{1/2}\big)\big(\|g_R\|_k + \|\nabla g_R\|_k\big).
       $$
     Since $[\mathcal M_1, \chi_R] h$ is supported on $\{|v| \ge R_N\}$, (21) gives $\|\langle\nabla\rangle^{102}[\mathcal M_1, \chi_R] h\|_k \lesssim N^{104}\langle k\rangle^C e^{-\eta R_N}|k||\V(k)|G(\alpha) \lesssim N^{-96}\langle k\rangle^C|k||\V(k)|G(\alpha)$, hence $\|\langle\nabla\rangle^{102} g_R\|_k \lesssim |k||\V(k)|G(\alpha)$ for all $k$. Therefore on $\{|k| < N^{-1/4}\}$,
     $$
     N^{-1/2}\|\mathcal D_j(\alpha)\|_{L^2(|v|\le R_N),k} \lesssim \mathrm{poly}(\log(2+N))\,R_N\big(N^{-3/4} + |k|\big)\big(N^{1/2}|k| + N|k|^{3/2}\big)G(\alpha).
     $$
     Integrating the square over $\{|k| < N^{-1/4}\}$ in $d \ge 8$ (using $\big(\int_{|k|<N^{-1/4}} |k|^{2p}\,dk\big)^{1/2} \lesssim N^{-(4+p)/4}$) yields a bound $\lesssim \mathrm{poly}(\log(2+N))\big(N^{-3/2} + N^{-9/8} + N^{-1} + N^{-5/8}\big)G(\alpha) \lesssim \mathrm{poly}(\log(2+N)) N^{-5/8} G(\alpha)$!

3. **Intermediate frequency $\{N^{-1/4} \le |k| \le N^{1/1000}\}$:** Split $\{v_0, v_1\}$ into three parts:
   - *(a) Far field $\{|v| > R_N\}$:* By (33) and (21), $N^{-1/2}\|\mathcal D_j(\alpha)\|_{L^2(|v|>R_N),k} \lesssim N^{5/2}\langle k\rangle^{C_2} e^{-\eta R_N}|k||\V(k)|G(\alpha) \lesssim N^{-197}\langle k\rangle^{C_2}|k||\V(k)|G(\alpha)$.
   - *(b) Near-resonant core $\{|v| \le R_N, |s| \le \delta_N/2\}$:* Here $\{|v| \le R_N\} \subset \{|v_0| \le R_N, |v_1| \le R_N\}$ so $\chi_R = 1$ and $h = h_R$ identically, and (32) yields $|\Delta\mathcal A_j| \le C(N^{-1} + M_N\delta_N^2 + \mu_N R_N^4\delta_N)$ and $|\nabla_{v_j}\Delta\mathcal A_j| \le C(N^{-1} + M_N\delta_N^2 + \mu_N R_N^4\delta_N + M_N|k|\delta_N)$. Applying Lemma 4 (23) at $\ell = 1, 2$ with $\|\langle\nabla\rangle^2 g_R\|_k \lesssim |k||\V(k)|G(\alpha)$ (so $|k|^{-2}\cdot|k|\V(k) = |k|^{-1}\V(k) \in L^2_k(\R^d)$ for $d \ge 3$, no $|k|^{-2}$ loss!):
     - From $|\Delta\mathcal A_j||\nabla^2 h_R|$ (using $N^{-1/2}\|\nabla^2 h_R\|_k \lesssim \mathrm{poly}(\log N)\langle k\rangle^C N^{1/2}|k|^{-1}|\V(k)|G(\alpha)$):
       $$
       \mathrm{poly}(\log(2+N))\,\langle k\rangle^C |\V(k)|\big(|k|^{-1} + 1\big)\,G(\alpha)\,\Big(N^{-1/2} + N^{1/2} M_N \delta_N^2 + N^{1/2}\mu_N\delta_N\Big).
       $$
       Computing exponents ($\mu_N = N^{-1/4}$, $M_N \asymp N^{1/16}\log(2+N)$, $\delta_N = N^{-7/24}$):
       $N^{1/2} M_N \delta_N^2 \asymp N^{\frac{1}{2} + \frac{1}{16} - \frac{7}{12}}\log(2+N) = N^{-1/48}\log(2+N)$, and $N^{1/2}\mu_N\delta_N = N^{\frac{1}{2} - \frac{1}{4} - \frac{7}{24}} = N^{-1/24}$.
     - From $|\nabla_{v_j}\Delta\mathcal A_j||\nabla h_R|$ (using $N^{-1/2}\|\nabla h_R\|_k \lesssim \mathrm{poly}(\log N)\langle k\rangle^C N^{1/6}|k|^{-1}|\V(k)|G(\alpha)$): the leading term is $N^{1/6} M_N |k|\delta_N = N^{\frac{1}{6} + \frac{1}{16} - \frac{7}{24}}|k|\log(2+N) = N^{-1/16}|k|\log(2+N)$, while the extra terms $\mu_N R_N^4 |k|$ and $M_N |k| N^{-1}$ contribute $N^{\frac{1}{6}-\frac{1}{4}} R_N^4 |k| = N^{-1/12} R_N^4 |k|$ and $N^{\frac{1}{6}+\frac{1}{16}-1}|k|\log(2+N) = N^{-37/48}|k|\log(2+N)$, both negligible.
     Integrating in $L^2_k$ (using $|k|^{-1}\langle k\rangle^C |\V(k)| \in L^2(\R^d)$ for $d \ge 3$) yields $\mathrm{poly}(\log(2+N)) N^{-1/48} G(\alpha)$!
   - *(c) Exterior region $\{|v| \le R_N, |s| \ge \delta_N/2\}$:* Insert the exact $K$-step expansion (24) with $K = 50$.
     - The $K$-th remainder is bounded directly by (33) and (25): $\mathrm{poly}(\log(2+N))\langle k\rangle^{C_K} N^{-1/2}|k||\V(k)|G(\alpha) \in L^2_k$.
     - For each $0 \le j \le K-1$, set $f_j := (-\frac{1}{N} R_1\mathcal L_{\mathrm{mod}}^R)^j R_1 g_R$. Expanding derivatives in $\nabla^{2-q} f_j$ ($q \in \{0,1\}$), there are $j+1$ factors of $R_1$ and at most $2j + 2 - q$ derivatives total distributed between $R_1$, $\mathcal A^{\mathrm{mod},R}$, and $g_R$; each derivative hitting $R_1$ costs $C|k||s|^{-1}$, and each $r$-th derivative hitting $\mathcal A^{\mathrm{mod},R}$ costs $C_r\langle k\rangle^r M_N^{(r-1)_+}$. Using the 1D Sobolev bound along $w_\parallel = \hat k\cdot(v_1 - v_0)$ ($ds = |k|\,dw_\parallel$),
       $$
       \big\|\varphi(s)\,\nabla^m g_R\big\|_{L^2_{v_0,v_1}} \le |k|^{-1/2}\|\varphi\|_{L^2_s}\sup_{w_\parallel}\|\nabla^m g_R(v_0, v_0 + w_\parallel\hat k + w_\perp)\|_{L^2_{v_0,w_\perp}} \lesssim |k|^{-1/2}\|\varphi\|_{L^2_s}\|\langle\nabla\rangle^{m+1} g_R\|_{L^2},
       $$
       where $|k|^{-1/2}$ cancels against $|k|\V(k)$ from $\|\langle\nabla\rangle^{m+1} g_R\|_k \lesssim |k||\V(k)|G(\alpha)$ ($m + 1 \le 2K + 1 < 102$). Split $\{|s| \ge \delta_N/2\}$ into three sub-intervals:
       - *Sub-interval I ($\delta_N/2 \le |s| \le (2M_N)^{-1}$):* Here $M_N \le |s|^{-1}$, so $|\nabla^{2-q} f_j|$ is bounded by $C_j N^{-j}\langle k\rangle^{2j+2}|s|^{-(3j+3-q)}$ times derivatives of $g_R$. Multiplying by $N^{-1/2}$ and (32), the worst $L^2_s$-norm over $[\delta_N/2, (2M_N)^{-1}]$ occurs for $q = 0$: $M_N s^2\cdot s^{-(3j+3)} = M_N s^{-(3j+1)}$ (norm $\asymp M_N \delta_N^{-3j-1/2}$), $\mu_N R_N^4 |s|\cdot s^{-(3j+3)} = \mu_N R_N^4 s^{-(3j+2)}$ (norm $\asymp \mu_N R_N^4 \delta_N^{-3j-3/2}$), and $N^{-1} s^{-(3j+3)}$ (norm $\asymp N^{-1}\delta_N^{-3j-5/2}$); and for $q = 1$: $M_N |k| |s|\cdot s^{-(3j+2)} = M_N |k| s^{-(3j+1)}$ (norm $\asymp M_N |k|\delta_N^{-3j-1/2}$), plus the negligible terms $\mu_N R_N^4 |k| s^{-(3j+2)}$ (at $j=0$: $N^{-\frac{1}{2}-\frac{1}{4}+\frac{21}{48}} R_N^4 = N^{-5/16} R_N^4$) and $M_N |k| N^{-1} s^{-(3j+2)}$ (at $j=0$: $N^{-\frac{1}{2}+\frac{1}{16}-1+\frac{21}{48}}\log(2+N) = N^{-1}\log(2+N)$). At $j = 0$, the leading exponents are $-\frac{1}{2} + \frac{1}{16} + \frac{7}{48} = -\frac{7}{24}$, $-\frac{1}{2} - \frac{1}{4} + \frac{21}{48} = -\frac{5}{16}$, and $-\frac{1}{2} - 1 + \frac{35}{48} = -\frac{37}{48}$; each increment $j \mapsto j + 1$ multiplies by $N^{-1}\delta_N^{-3} = N^{-1/8} \ll 1$!
       - *Sub-interval II ($(2M_N)^{-1} \le |s| \le 1$):* Here $|s|^{-1} \le 2M_N$ and (33) gives $|\Delta\mathcal A_j| + |\nabla_{v_j}\Delta\mathcal A_j| \le C\langle k\rangle$. At $j = 0$ (no $M_N$ loss), the worst term is $N^{-1/2}\|s^{-3}\|_{L^2((2M_N)^{-1},1)} \asymp N^{-1/2} M_N^{5/2} \asymp N^{-11/32}(\log N)^{5/2}$. For $j \ge 1$, $|\nabla^{2-q} f_j| \lesssim N^{-j}\langle k\rangle^{2j+2} M_N^{2j+2}|s|^{-(j+1)}$, giving $N^{-1/2-j} M_N^{2j+2} M_N^{j+1/2} = N^{-\frac{1}{2} + \frac{5}{32} - \frac{13}{16}j}\mathrm{poly}(\log N) \le N^{-37/32}\mathrm{poly}(\log N)$.
       - *Sub-interval III ($|s| \ge 1$):* Here $|s|^{-(j+1)} \in L^2(|s| \ge 1)$ with $O(1)$ norm, and (33) gives $\le C\langle k\rangle$, yielding $N^{-1/2-j} M_N^{(2j+1)_+} \le N^{-7/16}\log(2+N)$.

Summing all regions over $0 \le j \le K-1$ and integrating in $d^*\alpha$ establishes (31). $\square$

---

### 5.3. Lemma 6 (Bounds on the Off-Diagonal Collision Operator $\mathcal K_1$ and $\Lc R_0^N$)

Under the hypotheses of Theorem 2 ($d \ge 8$),
$$
\3 \mathcal K_1 \Lc\tilde g_1^N \3 + \3 \Lc R_0^N \3 \lesssim_{\Vc,\beta,d,\mathfrak G} N^{-1/10}\,\mathrm{poly}(\log(2+N)).
\tag{34}
$$

*Proof.* We use the following elementary identity-theorem tool throughout:

**Schwarz-reflection contour deformation.** Let $Q := [-1, 1] \times [-1, 0]$. Suppose $F : Q \to \C$ is continuous on $Q$, holomorphic on $\operatorname{int}(Q)$, and satisfies $F(x) = F(0)$ for all $x \in [-1, 1]$. Then $G(w) := F(w) - F(0)$ extends holomorphically to $(-1,1)\times(-1,1)$ via $G(\bar w) := \overline{G(w)}$ (Schwarz reflection) and vanishes on $(-1,1)$; hence $G \equiv 0$ on $\operatorname{int}(Q)$, and by continuity $F(-i) = F(0)$.

For any $q \in \R^d\setminus\{0\}$, $\nu \in \Sp^{d-1}$ with $q\cdot\nu > 0$, $\theta \in (0, 1]$, and $\phi(v_1) = \frac{\sigma_0\theta}{\langle q\rangle\langle v_1\rangle}$, notice that for all $w \in Q$, $\Re\zeta_{q,w} \ge \frac{1}{N}$ uniformly on $Q$, so the fixed-$N$ energy estimate (identical to Lemma 3(iii) with $\frac{1}{N}\|W_p\nabla^\ell\tilde h_w\|^2$ on the LHS) implies that $h_{q,w} := (\widetilde{\mathcal M}_{1,q}^{(w)})^{-1} g_{q,w}$ is uniformly bounded in $H^3(\langle v\rangle^{2p} dv)$ on $Q$, holomorphic on $\operatorname{int}(Q)$, and continuous on $Q$ (by the resolvent identity and the analyticity of $w \mapsto \widetilde{\mathcal M}_{1,q}^{(w)}$). Furthermore, $\overline{h_{q, \bar w}}$ solves the conjugate PDE with $(q, \alpha, \nu, \theta)$ replaced by $(-q, -\alpha, \nu, \theta)$, since $A_0, B, \sqrt{M}, p_N$ are real-valued on real arguments! And for $w = x \in [-1, 1]$, the real diffeomorphism $\Phi_x(v_1) = v_1 + x\phi(v_1)\nu$ (Jacobian $1 + x\nu\cdot\nabla\phi(v_1) > 0$) transforms $\mathcal M_{1,q}^{-1} g_q$ composed with $\Phi_x$ into $h_{q,x}$. Thus, for any $\psi \in C^\infty_c$, testing against $\psi$ and applying Schwarz reflection yields $F(-i) = F(0)$ with zero Stokes-theorem overhead.

Write $h_q := \mathcal M_{1,q}^{-1} g_q$, $g_q(v_0, v_1) := -\sqrt{M}(v_1)\,q\V(q)\cdot\nabla_{v_0}\Lc g_0(\alpha, v_0)$, and $G(\alpha) := \|e^{\eta\langle v_0\rangle}\langle\nabla_{v_0}\rangle^{104}\Lc g_0(\alpha)\|_{L^2}$. Note that for any $w \in Q$ with $|\Im w| \le 1$, $|\partial^s\sqrt{M}(\Phi_w(v_1))| \le C_s\langle v_1\rangle^s\sqrt{M}(v_1)$, so $\|\langle v\rangle^p \nabla^s g_{q,w}\|_{L^2} \lesssim_{p,s} |q||\V(q)|\,G(\alpha)$. Also recall $\mathcal K_1\Lc\tilde g_1^N = \frac{i}{\sqrt{N}}\sum_{(a,j,l)} T_{a,j,l} h$, where $T_{a,j,l} h := \hat S_{a,2}^{1,+} R_2 \hat S_{j,l}^{2,-} h$ (carrying prefactor $\sqrt{2}\cdot(-\frac{1}{\sqrt{2}}) = -1$). We bound each of the six off-diagonal terms $(a,j,l)$ (writing $k_2 = k'$) and $\Lc R_0^N$:

1. **Terms $(0,0,1)$ and $(1,0,1)$** (valid in all $d \ge 2$): For $(0,0,1)$, $k_0' = -k-k', k_1' = k, k_2' = k'$, so $h$ is evaluated at momentum $k'$ and variables $(v_0, v_2)$, and $\hat L_2' = k'\cdot(v_2 - v_0) + k\cdot(v_1 - v_0)$:
   $$
   T_{0,0,1} h(k, v_0, v_1) = -\int_{\R^d} \sqrt{M}(v_1)\,k'\V(k')\cdot\nabla_{v_0}\int_{\R^d} \sqrt{M}(v_2)\,R_2\big(k\V(k)\cdot\nabla_{v_0} h_{k'}(v_0, v_2)\big)\,dv_2\,d^*k'.
   $$
   For fixed $k' \ne 0$: if $|k'| > N^{1/4}$, apply the undeformed bound (21) at $\ell = 2$ ($N^3$) with $|R_2| \le N$, $|\nabla_{v_0} R_2| \le N^2|k+k'|$, and Schwartz decay of $\V(k')$, giving $O(N^{-10} G(\alpha))$. If $0 < |k'| \le N^{1/4}$, test against $\psi \in C^\infty_c(\R^{2d}_{v_0,v_1})$ and deform $v_2 \mapsto \Phi_w(v_2)$ with $\nu = \hat k'$, $\theta = 1$. Since $\Re(R_{2,w}^{-1}) = \frac{1}{N} - (\Im w)\phi(v_2)|k'| \ge \frac{1}{N}$ on $Q$, Schwarz reflection sets $w = -i$, where $|R_{2,-i}| \le \sigma_0^{-1}\langle v_2\rangle\langle k'\rangle |k'|^{-1}$ and $|\nabla_{v_0} R_{2,-i}| \le |k+k'||R_{2,-i}|^2$. Applying Cauchy-Schwarz in $v_2$ (absorbing $\langle v_2\rangle^2$ into $\sqrt{M}(v_2)$) and Lemma 3(ii) (20) at $\ell = 1, 2$ (noting $\lambda_{k'}^{-1}|k'| = \sigma_0^{-1}\langle k'\rangle$, so $|k'|$ cancels completely in (20)!):
   $$
   \big\|T_{0,0,1} h\big\|_k \lesssim M_N |k|\,|\V(k)|\,G(\alpha) \int_{\R^d} |k'|^{-1}\langle k'\rangle^C\langle k+k'\rangle\V(k')^2\,d^*k' \lesssim M_N \langle k\rangle|k|\,|\V(k)|\,G(\alpha),
   $$
   finite for all $d \ge 2$ and square-integrable in $k$. Term $(1,0,1)$ is identical with $k\V(k)$ replaced by $(k-k')\V(k-k')$ and $\nabla_{v_0}$ hitting $R_2$ replaced by $\nabla_{v_1}(R_2\sqrt{M}(v_1))$ (only $\ell = 1$ on $h_{k'}$, no $M_N$ loss!), yielding $\|T_{1,0,1} h\|_k \lesssim G(\alpha)\int |k'|^{-1}\langle k'\rangle^C\V(k')^2\langle k-k'\rangle^2|\V(k-k')|\,d^*k'$, whose $L^2_k$-norm is $\lesssim G(\alpha)$ for all $d \ge 2$. Multiplying by $N^{-1/2}$ yields $O(N^{-7/16}\log(2+N) G(\alpha))$.

2. **Terms $(0,2,1)$ and $(1,2,1)$** (valid in all $d \ge 6$):
   - For $(0,2,1)$, $k_0' = -k-k', k_1' = k, k_2' = k'$, so $h$ sits at momentum $q' = k+k'$ in variables $(v_0, v_2)$, with $\hat L_2' = k'\cdot(v_2 - v_0) + k\cdot(v_1 - v_0)$, outer $k'\V(k')\cdot\nabla_{v_0}$, and inner $k\V(k)\cdot\nabla_{v_2}$. If $|q'| > N^{1/4}$, use (21) with Schwartz decay of $\V(q')$ (giving $O(N^{-10} G(\alpha))$). If $0 < |q'| \le N^{1/4}$ (and $k' \ne 0, -k$), deform $v_2 \mapsto \Phi_w(v_2)$ with $\nu := \nu_{k', q'} = \frac{\hat k' + \hat q'}{|\hat k' + \hat q'|}$, $\theta = 1$. Setting $\psi := \angle(-k', q') \in (0, \pi]$, we have $k'\cdot\nu = |k'|\sin(\psi/2) > 0$ and $q'\cdot\nu = |q'|\sin(\psi/2) > 0$. By Schwarz reflection at $w = -i$, $|R_{2,-i}| \le \sigma_0^{-1}\langle v_2\rangle\langle q'\rangle (|k'|\sin(\psi/2))^{-1}$ and $|\nabla_{v_0} R_{2,-i}| \le |q'||R_{2,-i}|^2$. Applying Lemma 3(ii) (20) at $\ell = 1$ (for $\nabla_{v_0} R_2 \cdot \nabla_{v_2} h_{q',-i}$) and $\ell = 2$ (for $R_2\cdot\nabla_{v_0}\nabla_{v_2} h_{q',-i}$) gives
     $$
     \|T_{0,2,1} h\|_k \lesssim M_N |k|\,|\V(k)|\,G(\alpha) \int_{\R^d} \big(1 + |q'||k'|^{-1}\big)\langle q'\rangle^C |\V(k')|\,|\V(q')|\,\big(\sin(\psi/2)\big)^{-4}\,d^*k'.
     $$
     To verify uniform boundedness of this integral in $k \in \R^d$ for $d \ge 6$: split into (i) $|k'| \ge 2|k|$ (where $\sin(\psi/2) \ge \frac{1}{2}$ and $|q'||k'|^{-1} \le \frac{3}{2}$), (ii) $|k'| \le |k|/2$ (where $\hat q' = \hat k + O(|k'|/|k|)$, so integrating $\hat k' \in \Sp^{d-1}$ first gives $\int |\hat k' + \hat q'|^{-4}\,d\hat k' \lesssim 1$ in $d \ge 6$, then $|k'|^{-1}$ integrates against $|k'|^{d-1}\,d|k'|$), (iii) $|q'| \le |k|/2$ (change to $q'$, same), and (iv) $|k'|, |q'| \in (|k|/2, 2|k|)$ (where $|q'||k'|^{-1} \le 4$; in cylindrical coordinates $k' = s\hat k + \rho\omega$ with $\omega \in \Sp^{d-2}$, either $s \notin (-|k|, 0)$ giving $k'\cdot q' = s(|k|+s) + \rho^2 \ge 0$ and $|\hat k' + \hat q'| \ge \sqrt{2}$, or $s \in (-|k|, 0)$ giving $|\hat k' + \hat q'| \ge |\hat k'_\perp + \hat q'_\perp| = \rho(|k'|^{-1} + |q'|^{-1}) \ge \rho |k|^{-1}$, so $\int_0^{2|k|} (\rho/|k|)^{-4}\rho^{d-2}\,d\rho \lesssim |k|^{d-1}$ for all $d \ge 6$!). Hence $\|N^{-1/2} T_{0,2,1} h\|_{L^2_k} \lesssim N^{-1/2} M_N G(\alpha)$.
   - For $(1,2,1)$, $k_0' = -k, k_1' = k-k', k_2' = k'$, so $h$ sits at momentum $k$ in variables $(v_0, v_2)$, with $\hat L_2' = k'\cdot(v_2 - v_0) + (k-k')\cdot(v_1 - v_0)$, outer $k'\V(k')\cdot\nabla_{v_1}$, and inner $(k-k')\V(k-k')\cdot\nabla_{v_2}$. For $|k| > N^{1/4}$, use (21) + Schwartz $\V(k)$. For $0 < |k| \le N^{1/4}$, deform $v_2 \mapsto \Phi_{-i}(v_2)$ with $\nu := \nu_{k', k}$ and $\theta = 1$; since only $\nabla_{v_1}(R_2\sqrt{M}(v_1))$ appears, only $\ell = 1$ on $h_{k,-i}$ is used (no $M_N$ loss!), yielding
     $$
     \|T_{1,2,1} h\|_k \lesssim \langle k\rangle^C |\V(k)|\,G(\alpha) \int_{\R^d} |k'|^{-1}\langle k-k'\rangle^2 |\V(k')|\,|\V(k-k')|\,\big(\sin(\angle(-k',k)/2)\big)^{-4}\,d^*k',
     $$
     uniformly bounded in $k$ for $d \ge 6$ (integrate $\hat k' \in \Sp^{d-1}$ first, then $|k'|^{d-2}\,d|k'|$), giving $\|N^{-1/2} T_{1,2,1} h\|_{L^2_k} \lesssim N^{-1/2} G(\alpha)$.

3. **Terms $(0,1,2)$ and $(1,0,2)$** (this is where $d \ge 8$ enters): Write $T_{0,1,2} h(k, v_0, v_1) = \int_{\R^d} I_{0,1,2}(k', k, v_0, v_1)\,d^*k'$, where (putting $q' := k + k'$)
   $$
   I_{0,1,2}(k', k, v_0, v_1) := -\int_{\R^d} \sqrt{M}(v_2)\,k'\V(k')\cdot\nabla_{v_0}\Big[R_2\sqrt{M}(v_2)\big(k'\V(k')\cdot\nabla_{v_1} h_{q'}(v_0, v_1)\big)\Big]\,dv_2,
   $$
   with $\hat L_2' = k\cdot(v_1 - v_0) + k'\cdot(v_2 - v_0) = q'\cdot(v_1 - v_0) + k'\cdot(v_2 - v_1)$. Similarly, $T_{1,0,2} h = \int I_{1,0,2}(k', k, v_0, v_1)\,d^*k'$ has $q' := k - k'$, $\hat L_2' = q'\cdot v_1 - k\cdot v_0 + k'\cdot v_2 = k\cdot(v_1 - v_0) + k'\cdot(v_2 - v_1)$, outer $k'\V(k')\cdot\nabla_{v_1}$, and inner $k'\V(k')\cdot\nabla_{v_0}$. We present the complete proof for $T_{0,1,2}$ and note the identical (even slightly cleaner) sign for $T_{1,0,2}$:

   - *High-momentum tail $\mathcal E_{\mathrm{hi}} := \{\max(|k'|, |q'|) > N^{1/1000}\}$:* For fixed $k'$, shift $v_2 \mapsto v_2 - i\hat k'$ in the $v_2$-integral (valid by Cauchy's theorem since $M(z_2) R_2(z_2)$ is holomorphic in $\Im(k'\cdot z_2) < \frac{1}{N}$ and Gaussian-decaying, with $|M(v_2 - i\hat k')| = e^{\beta/2} M(v_2)$), yielding $|R_2| \le |k'|^{-1}$ and $|\nabla_{v_0} R_2| \le |q'||k'|^{-2}$. Applying the undeformed bound (21) at $\ell = 1, 2$ ($N^3$) gives $\|I_{0,1,2}(k', k)\|_{L^2_{v_0,v_1}} \lesssim N^3(|k'|^{-1}|q'| + 1)\langle q'\rangle^C |\V(k')|^2|\V(q')|\,G(\alpha)$. Since $\max(|k'|, |q'|) > N^{1/1000}$ forces $|\V(k')||\V(q')| \le C N^{-10}\langle k\rangle^{-d-10}\langle k'\rangle^{-d-10}$ (as $|k| \le |k'| + |q'|$), integrating in $k'$ (using $|k'|^{-1} \in L^1_{\mathrm{loc}}(\R^d)$) and $L^2_k$ gives $O(N^{-7.5} G(\alpha))$.

   - *Large-exchange region $f_{\mathrm{large}}(k) := \int_{\mathcal E_{\mathrm{hi}}^c,\,|k'| > |k|/4} I_{0,1,2}(k', k)\,d^*k'$:* Expand $\|f_{\mathrm{large}}\|_k^2 = \iint \langle I_{0,1,2}(k', k), I_{0,1,2}(k'', k)\rangle\,d^*k'\,d^*k''$ (with $q' = k+k', q'' = k+k''$). For a.e. $(k', k'')$, we have $q', q'' \ne 0$ and $\hat q' \ne \hat q''$. First, while $w = x \in [-1, 1]$ is real, shift $v_2'' \mapsto v_2'' - i\hat k''$ in the ket and $v_2' \mapsto v_2' - i\hat k'$ in the bra (prior to conjugation, giving $+i\hat k'$ in the conjugated integral). Next define
     $$
     \nu := \nu_{-q', q''} = \frac{-\hat q' + \hat q''}{|-\hat q' + \hat q''|}, \qquad
     \theta := \tfrac{1}{8}, \qquad
     \phi(v_1) := \frac{\sigma_0\,\theta}{\max(\langle q'\rangle, \langle q''\rangle)\langle v_1\rangle}, \qquad
     \Phi_w(v_1) := v_1 + w\phi(v_1)\nu,
     $$
     so $\theta_{q'} := \frac{\theta\langle q'\rangle}{\max(\langle q'\rangle,\langle q''\rangle)} \in (0,1]$ and $\theta_{q''} := \frac{\theta\langle q''\rangle}{\max(\langle q'\rangle,\langle q''\rangle)} \in (0,1]$. For all $w \in Q = [-1,1]\times[-1,0]$, since $|k| < 4\min(|k'|, |k''|)$ and $\sigma_0 \le \min(1, \frac{1}{100\beta})$, we have $|\phi(v_1)(k\cdot\nu)| \le \frac{\sigma_0}{8}|k| \le \frac{1}{2}\min(|k'|, |k''|)$, hence:
     $$
     \Re(R_{2,w}'')^{-1} = \tfrac{1}{N} + |k''| + (-\Im w)\phi(v_1)(k\cdot\nu) \ge \tfrac{1}{2}|k''|,
     \qquad
     \Re(\overline{R_{2,\bar w}'})^{-1} = \tfrac{1}{N} + |k'| - (-\Im w)\phi(v_1)(k\cdot\nu) \ge \tfrac{1}{2}|k'|.
     $$
     (For $T_{1,0,2}$, the coefficient of $v_1$ in $\hat L_2''$ is $q'' = k - k''$, so the shift adds $+|\Im w|\phi(v_1)(q''\cdot\nu) \ge 0$ to $\Re(R_{2,w}'')^{-1}$ and $+|\Im w|\phi(v_1)((-q')\cdot\nu) \ge 0$ to $\Re(\overline{R_{2,\bar w}'})^{-1}$ — even with $\theta = 1$!) Meanwhile, $q''\cdot\nu = |q''|\sin(\vartheta/2) > 0$ and $(-q')\cdot\nu = |q'|\sin(\vartheta/2) > 0$ where $\vartheta := \angle(q', q'') \in (0, \pi]$ satisfies $2\sin(\vartheta/2) = |\hat q'' - \hat q'|$. By Schwarz reflection on $Q$ (applied to $F(w) = \int_{\R^{2d}} \overline{I_{0,1,2,\bar w}(k', v_0, v_1)}\,I_{0,1,2,w}(k'', v_0, v_1)\,\det D\Phi_w(v_1)\,dv_0\,dv_1$, where $\det D\Phi_w(v_1) = 1 + w\,\nu\cdot\nabla\phi(v_1)$ is bounded on $Q$), we evaluate the pairing at $w = -i$ (with $\bar w = +i$ in the bra, applying Lemma 3(ii) to $\overline{h_{q',i}}$ with $(-q', -\alpha, \nu, \theta_{q'})$). Using $|q''||k''|^{-1} < 5$, $|q'||k'|^{-1} < 5$, and Lemma 3(ii) (20) at $\ell = 1, 2$ (where $\lambda_{q''}^{-1}|q''| = \frac{16\max(\langle q'\rangle,\langle q''\rangle)}{\sigma_0|\hat q'' - \hat q'|}$ has zero $|q''|$ singularity!):
     $$
     \big|\langle I_{0,1,2}(k', k), I_{0,1,2}(k'', k)\rangle\big| \lesssim M_N^2 G(\alpha)^2 \langle q'\rangle^C\langle q''\rangle^C |\V(k')|\,|\V(q')|\,|\V(k'')|\,|\V(q'')|\,|\hat q'' - \hat q'|^{-6}.
     $$
     Integrating over $k, k', k''$ (changing $(k', k'') \mapsto (q', q'')$, bounding $|\V(q'-k)||\V(q''-k)| \le \frac{1}{2}(|\V(q'-k)|^2 + |\V(q''-k)|^2)$ to integrate $k$ out first giving $\|\V\|_{L^2}^2$, and writing $q'' = r\omega$ with $\omega \in \Sp^{d-1}$):
     $$
     \|f_{\mathrm{large}}\|_{L^2_k}^2 \lesssim M_N^2 G(\alpha)^2 \|\V\|_{L^2}^2 \Big(\int_{\R^d}\langle q'\rangle^C|\V(q')|\,dq'\Big)\Big(\int_0^\infty r^{d-1}\langle r\rangle^C\sup_\omega|\V(r\omega)|\,dr\Big)\Big(\int_{\Sp^{d-1}}|\omega - e_1|^{-6}\,d\omega\Big) < \infty
     $$
     for all $d \ge 8$ (since $\int_0^\pi (2\sin(\vartheta/2))^{-6}(\sin\vartheta)^{d-2}\,d\vartheta < \infty \iff d \ge 8$; at $d = 8$ this integral equals $5\pi/16$). Hence $\|N^{-1/2} f_{\mathrm{large}}\|_{L^2_k} \lesssim N^{-7/16}\log(2+N) G(\alpha)$.

   - *Small-exchange region $f_{\mathrm{small}}(k) := \int_{\mathcal E_{\mathrm{hi}}^c,\,|k'| \le |k|/4} I_{0,1,2}(k', k)\,d^*k'$:* Here $\frac{3}{4}|k| \le |q'| \le \frac{5}{4}|k|$ and $|q'| \le N^{1/1000}$ (so $|k| \le \frac{4}{3}N^{1/1000}$). Split further:
     - *(i) $|k| < \frac{4}{3} N^{-1/4}$:* Shift $v_2 \mapsto v_2 - i\hat k'$ and use (21) at $\ell = 1, 2$ ($N^3$) with $|q'||k'|^{-1}$ and $|q'|\V(q')$ from $g_{q'}$: $\|I_{0,1,2}(k', k)\|_{L^2} \lesssim N^3 |q'|^2|k'|^{-1} G(\alpha)$, whose $k'$-integral over $|k'| \le |k|/4$ is $\lesssim N^3 |k|^{d+1}$. Taking the $L^2_k$-norm over $|k| < \frac{4}{3} N^{-1/4}$ gives $\lesssim N^3 (N^{-1/4})^{3d/2 + 1} \le N^{-13/4}$ (for $d \ge 8$), so $\|N^{-1/2} f_{\mathrm{small}}\|_{L^2(|k|<\frac{4}{3}N^{-1/4})} \lesssim N^{-3/4} G(\alpha)$.
     - *(ii) $\frac{4}{3} N^{-1/4} \le |k| \le \frac{4}{3} N^{1/1000}$:* Write $k' = k'_\parallel\hat k + k'_\perp$ with $k'_\perp \in k^\perp \cong \R^{d-1}$. Note $N^{-1/4} \le \frac{3}{4}|k| \le |q'| \le N^{1/1000}$, so Lemma 4 (23) applies to $h_{q'}$ directly. Split $f_{\mathrm{small}} = f_A + f_B$ at $|k'_\perp| < N^{-1/5}$ vs $|k'_\perp| \ge N^{-1/5}$:
       - *Part A ($|k'_\perp| < N^{-1/5}$):* Shift $v_2 \mapsto v_2 - i\hat k'$, split $h_{q'} = h_{q',R} + (1 - \chi_R) h_{q'}$ (the outer part is $O(N^{-196})$ by (21)), and apply Lemma 4 (23) at $\ell = 1, 2$:
         $$
         \|I_{0,1,2}(k', k)\|_{L^2} \lesssim \mathrm{poly}(\log(2+N))\langle q'\rangle^C |\V(k')|\,|\V(q')|\big(N |q'|^{-1} + N^{2/3}|k'|^{-1}\big)\,G(\alpha).
         $$
         Integrating over $|k'| \le |k|/4, |k'_\perp| < N^{-1/5}$ (using $|k'_\parallel| \le |k|/4$, $|q'| \ge \frac{3}{4}|k|$, $|k'|^{-1} \le |k'_\perp|^{-1}$, and $d \ge 8$ so $\mathrm{Vol}_{d-1}(|k'_\perp| < N^{-1/5}) \lesssim N^{-7/5}$ and $\int_{|k'_\perp|<N^{-1/5}} |k'_\perp|^{-1} \lesssim N^{-6/5}$) yields $\|N^{-1/2} f_A\|_{L^2_k} \lesssim \mathrm{poly}(\log(2+N))\big(N^{-9/10} + N^{-1.03}\big)G(\alpha)$.
       - *Part B ($|k'_\perp| \ge N^{-1/5}$):* Write $\|f_B\|_k^2 = \iint \langle I_{0,1,2}(k', k), I_{0,1,2}(k'', k)\rangle\,d^*k'\,d^*k''$ and let $\vartheta_\perp := \angle(k'_\perp, k''_\perp) \in [0, \pi]$. Partition the double integral at $\vartheta_\perp < N^{-1/5}$ vs $\vartheta_\perp \ge N^{-1/5}$:
         - *Sub-part B1 ($\vartheta_\perp < N^{-1/5}$):* Use Cauchy-Schwarz and the exact same $v_2$-shift + Lemma 4 (23) bound on each factor (noting $N^{2/3}|k'|^{-1} \le N^{2/3+1/5} = N^{13/15} \ll N|q'|^{-1}$ since $|q'| \le N^{1/1000}$!). For fixed $k'$, the angular measure of $\{\hat k''_\perp \in \Sp^{d-2} : \angle(k'_\perp, k''_\perp) < N^{-1/5}\}$ is $\lesssim (N^{-1/5})^{d-2} \le N^{-6/5}$ for $d \ge 8$. Integrating $|k''_\parallel|, |k''_\perp|$ (bounded by $C|k|^d$ for $|k|\le 1$, canceling $|q'|^{-1}|q''|^{-1} \lesssim |k|^{-2}$, and by $C$ for $|k| \ge 1$ using $\V(q')$) yields $N^{-1}\|f_B\|_{B1}^2 \lesssim \mathrm{poly}(\log(2+N)) N^{-1} \cdot N^2 \cdot N^{-6/5} G(\alpha)^2 = \mathrm{poly}(\log(2+N)) N^{-1/5} G(\alpha)^2$!
         - *Sub-part B2 ($\vartheta_\perp \ge N^{-1/5}$):* First shift $v_2'' \mapsto v_2'' - i\hat k''$ and $v_2' \mapsto v_2' - i\hat k'$ (prior to conjugation) while $w = x \in [-1, 1]$ is real. Next deform $v_1 \mapsto \Phi_w(v_1)$ with $\theta = 1$ and the **$k$-orthogonal** unit vector
           $$
           \nu := \nu_{-k'_\perp, k''_\perp} = \frac{-\hat k'_\perp + \hat k''_\perp}{|-\hat k'_\perp + \hat k''_\perp|} \in k^\perp \cap \Sp^{d-1},
           \qquad
           \phi(v_1) := \frac{\sigma_0}{\max(\langle q'\rangle, \langle q''\rangle)\langle v_1\rangle}.
           $$
           Because $k\cdot\nu = 0$, for $T_{0,1,2}$ the denominators $R_2''$ and $\overline{R_2'}$ are **completely independent of $w$**, retaining $\Re(R_2''^{-1}) \ge |k''|$ and $\Re(\overline{R_2'}^{-1}) \ge |k'|$ globally on $Q$! (And for $T_{1,0,2}$, taking instead $\nu := -\nu_{-k'_\perp, k''_\perp} = \nu_{k'_\perp, -k''_\perp} \in k^\perp \cap \Sp^{d-1}$ gives $q''\cdot\nu = (-k''_\perp)\cdot\nu = |k''_\perp|\sin(\vartheta_\perp/2) > 0$ and $(-q')\cdot\nu = k'_\perp\cdot\nu = |k'_\perp|\sin(\vartheta_\perp/2) > 0$, adding non-negative real parts to $\Re(R_2''^{-1})$ and $\Re(\overline{R_2'}^{-1})$!) Moreover, for $T_{0,1,2}$ we have $q''\cdot\nu = |k''_\perp|\sin(\vartheta_\perp/2) > 0$ and $(-q')\cdot\nu = |k'_\perp|\sin(\vartheta_\perp/2) > 0$ (since $|-\hat k'_\perp + \hat k''_\perp| = 2\sin(\vartheta_\perp/2)$). By Schwarz reflection on $Q$ (including $\det D\Phi_w(v_1) = 1 + w\,\nu\cdot\nabla\phi(v_1)$) at $w = -i$ and Lemma 3(ii) (20) at $\ell = 1, 2$ (using $|q''||k''|^{-1} \le \frac{5}{4}|k||k''_\perp|^{-1}$),
           $$
           \big|\langle I_{0,1,2}(k', k), I_{0,1,2}(k'', k)\rangle\big| \lesssim M_N^2 G(\alpha)^2 \langle q'\rangle^C\langle q''\rangle^C |\V(k')|\,|\V(q')|\,|\V(k'')|\,|\V(q'')|\,|q'|^3|q''|^3 |k'_\perp|^{-3}|k''_\perp|^{-3}\big(\sin(\vartheta_\perp/2)\big)^{-6}.
           $$
           In cylindrical coordinates $k'' = k''_\parallel\hat k + r''\hat k''_\perp$ ($r'' > 0, \hat k''_\perp \in \Sp^{d-2}$), the Jacobian is $(r'')^{d-2}\,dr''\,d\hat k''_\perp\,dk''_\parallel$. Since $d \ge 8$, $(r'')^{d-5} \ge (r'')^3$ is non-singular at $r'' = 0$, and the angular integral satisfies
           $$
           \int_{\vartheta_\perp \ge N^{-1/5}} \big(\sin(\vartheta_\perp/2)\big)^{-6}(\sin\vartheta_\perp)^{d-3}\,d\vartheta_\perp \lesssim \log(2+N) \qquad (d \ge 8; \text{ even } O(1) \text{ for } d \ge 9)!
           $$
           Integrating $k', k'', k$ (using $|\V(k')||\V(q')| \le C\langle k\rangle^{-d-10}\langle k'\rangle^{-d-10}$) yields $N^{-1}\|f_B\|_{B2}^2 \lesssim N^{-1} M_N^2 \log(2+N) G(\alpha)^2 \asymp N^{-7/8}(\log(2+N))^3 G(\alpha)^2$.
     Combining parts A, B1, B2 yields $\|N^{-1/2} f_{\mathrm{small}}\|_{L^2_k} \lesssim \mathrm{poly}(\log(2+N)) N^{-1/10} G(\alpha)$!

4. **Bound on $\Lc R_0^N$** (valid in all $d \ge 2$): Recall (30). The first term $\operatorname{div}_{v_0}((A_0^N(\alpha, v_0) - A_0(v_0))\nabla_{v_0}\Lc g_0)$ is bounded identically to Theorem 1 Step 3 by $C N^{-1}\|\langle\nabla_{v_0}\rangle^4\mathfrak g\|_{L^2}$ in $L^2_\alpha L^2_{v_0}$. For the second term $T_2(\alpha) := \frac{1}{N}\hat S_0^+ R_1\mathcal L_{\mathrm{mod}}\mathcal M_1^{-1}\hat S_1^-\Lc g_0(\alpha)$, split the $k$-integral into $|k| > N^{1/4}$ (bounded by $O(N^{-7} G(\alpha))$ via (21) at $\ell = 3$ and Schwartz $\V(k)$) and $0 < |k| \le N^{1/4}$. For fixed $0 < |k| \le N^{1/4}$ and $\psi \in C^\infty_c(\R^d_{v_0})$, deform $v_1 \mapsto \Phi_w(v_1)$ with $\nu = \hat k$, $\theta = 1$; note that $\frac{1}{N}\widetilde{\mathcal L}_{\mathrm{mod}}^{(w)} h_w = g_w - \zeta_w h_w$ is holomorphic on $\operatorname{int}(Q)$ and continuous on $Q$. Applying Schwarz reflection at $w = -i$, where $|R_{1,-i}| \le \sigma_0^{-1}\langle v_1\rangle\langle k\rangle|k|^{-1}$ and $|\nabla_{v_0} R_{1,-i}| \le |k||R_{1,-i}|^2$, and using Lemma 3(ii) (20) at $\ell = 1, 2, 3$ (giving at most $M_N^2$ from $(\ell - 1)_+ = 2$, and canceling $|k|^{-1}$ against $|k|\V(k)$ from $\hat S_0^+$), we obtain
   $$
   \|T_2(\alpha)\|_{L^2_{v_0}} \lesssim N^{-1} M_N^2 G(\alpha) \int_{\R^d} \langle k\rangle^C \V(k)^2\,d^*k \lesssim N^{-7/8}(\log(2+N))^2 G(\alpha).
   $$

Integrating all bounds over $d^*\alpha$ establishes (34). $\square$

---

### 5.4. Conclusion of Theorem 2

Applying Lemma 1 Eq. (4) for a.e. $\alpha \in \R$ with $\Lc R_2^N = 0$, integrating over $d^*\alpha$, using Plancherel's theorem, and combining (29), (31), and (34) yields
$$
\Big(\int_0^\infty e^{-2\tau}\|G_0^{N,2}(N\tau) - G_0(\tau)\|_{L^2(M\,dv)}^2\,d\tau\Big)^{1/2}
\le \big(\3\Lc R_0^N\3^2 + \3\Lc R_1^N\3^2\big)^{1/2}
\lesssim_{\Vc,\beta,d,\mathfrak G} N^{-1/48}\,\mathrm{poly}(\log(2+N)),
$$
since $\frac{1}{48} < \frac{1}{10}$. In particular, for any $T > 0$, $\int_0^T \|G_0^{N,2}(N\tau) - G_0(\tau)\|_{L^2(M\,dv)}^2\,d\tau \le e^{2T}\3\Lc g_0^{N,2} - \Lc g_0\3^2 \to 0$ as $N \to \infty$. $\square$

---

## 6. Independent Numerical Verification

All computations were executed single-threaded in Python via [reproduce.py](file://reproduce.py), producing [data.json](file://data.json). Exact reproduction command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=./.tmp/PC-011491 python3 submission/PC-011491/reproduce.py
```

### Test 1: $m_0 = 1, \kappa = 0, d = 2$, Gaussian potential ($\V(k) = e^{-|k|^2/2}$, $\beta = 1$, $\alpha = 1.5$, $R_{\max} = 10$)
Faddeeva identity check: `diff_par = 2.84e-16`, `diff_per = 2.84e-16`.

Grid convergence at $N = 80$:

| $N_r$ | $\|\Lc g_0^{N,1} - \Lc g_0\|_{L^2}$ |
|---:|---:|
| 100 | $5.8789 \times 10^{-4}$ |
| 200 | $5.8950 \times 10^{-4}$ |
| 400 | $5.8990 \times 10^{-4}$ |
| 800 | $5.9000 \times 10^{-4}$ |
| 1600 | $5.9003 \times 10^{-4}$ |

$N$-convergence at $N_r = 800$ (confirming the $O(N^{-1})$ rate of Theorem 1):

| $N$ | Error | $N \times \text{Error}$ | Observed rate |
|---:|---:|---:|---:|
| 20 | $2.2923 \times 10^{-3}$ | $0.04585$ | — |
| 40 | $1.1686 \times 10^{-3}$ | $0.04674$ | $0.9720$ |
| 80 | $5.9000 \times 10^{-4}$ | $0.04720$ | $0.9859$ |
| 160 | $2.9645 \times 10^{-4}$ | $0.04743$ | $0.9930$ |
| 320 | $1.4858 \times 10^{-4}$ | $0.04755$ | $0.9965$ |
| 640 | $7.4382 \times 10^{-5}$ | $0.04760$ | $0.9983$ |

### Test 2: $m_0 = 1, \kappa = 0, d = 2$, compactly supported radial bump ($\Vc(x) = e^{-1/(1-|x|^2)}\mathds1_{|x|<1}$, $k_{\max} = 24$, tail indicator $k^2|\V(k)|^2 = 3.214 \times 10^{-6}$)
Grid convergence at $N = 80$: $N_r = 200, 400, 800, 1600$ give $5.2947 \times 10^{-4},\; 5.2949 \times 10^{-4},\; 5.2949 \times 10^{-4},\; 5.2950 \times 10^{-4}$.

$N$-convergence at $N_r = 800$:

| $N$ | Error | $N \times \text{Error}$ | Observed rate |
|---:|---:|---:|---:|
| 20 | $2.1027 \times 10^{-3}$ | $0.04205$ | — |
| 40 | $1.0564 \times 10^{-3}$ | $0.04226$ | $0.9930$ |
| 80 | $5.2949 \times 10^{-4}$ | $0.04236$ | $0.9965$ |
| 160 | $2.6507 \times 10^{-4}$ | $0.04241$ | $0.9983$ |
| 320 | $1.3261 \times 10^{-4}$ | $0.04244$ | $0.9991$ |
| 640 | $6.6327 \times 10^{-5}$ | $0.04245$ | $0.9996$ |

### Test 3: Padé-Landau coercivity, remainder ratio, and 1D symmetrized Airy-like residual ($\alpha = 0.7, L = 4$)
- Derivative ratio test (Eq. (6)): `ratio_par = 1.1276`, `ratio_per = 0.9003`.
- Coercivity Eq. (19) across 175 random points ($N = 1000$, $\mu_N = 1000^{-1/4}$, $\sigma_0 = 0.05$, $w \in Q$, $r \in [0, 30]$): minimum eigenvalue ratio of $A_0(v_1)^{-1/2}\Re_{\mathrm{sym}}(J_w^T \mathcal A^{\mathrm{mod}}(\zeta', \Phi_w(v_1)) J_w) A_0(v_1)^{-1/2}$ is $0.5834$ (well above the proved lower bound $0.25$).
- Padé remainder max ratio $|\mathcal A - \mathcal A^{\mathrm{mod}}| / (N^{-1} + M_N s^2 + \mu_N |v|^4 |s|)$: $N = 100, 400, 1600, 6400$ ($M_N = 2.667, 2.908, 3.172, 3.459$) give $0.0390,\; 0.0507,\; 0.0561,\; 0.0617$ (bounded $O(1)$).
- Symmetrized 1D Airy-like discrepancy residual grid convergence at $N = 204800$: $n_{\mathrm{pts}} = 401, 801, 1601, 3201$ give `res_pade` $= 0.60756,\; 0.60831,\; 0.60849,\; 0.60854$.
- $N$-convergence at $n_{\mathrm{pts}} = 1601$ (comparing flat $O(1)$ un-corrected $A_0$ residual vs decaying Padé-Landau residual, theoretical rate $\frac{1}{3} - \frac{1}{16} = 0.2708$ with growing $M_N$ and $\frac{1}{3} = 0.3333$ with fixed $M_N$):

| $N$ | `res_A0` | `res_pade` | Rate (`pade`) | `res_pade_fixed` | Rate (`fixed`) |
|---:|---:|---:|---:|---:|---:|
| 800 | $2.5663$ | $2.0506$ | — | $1.9060$ | — |
| 3200 | $2.5585$ | $1.6503$ | $0.1566$ | $1.3882$ | $0.2286$ |
| 12800 | $2.5442$ | $1.2365$ | $0.2083$ | $0.9163$ | $0.2997$ |
| 51200 | $2.5314$ | $0.8800$ | $0.2453$ | $0.5733$ | $0.3383$ |
| 204800 | $2.5219$ | $0.6085$ | $0.2661$ | $0.3527$ | $0.3503$ |

### Test 4: Exact $d = 8$ angular integral
Quadrature verification of $I_d := \int_0^\pi (2\sin(\theta/2))^{-6}(\sin\theta)^{d-2}\,d\theta$:
- $d = 8$: $I_8 = 0.9817477042468107$ vs exact $5\pi/16 = 0.9817477042468103$ (`abs_diff = 3.33e-16`).
- $d = 9$: $I_9 = 0.5000000000000001$ vs exact $1/2 = 0.5$ (`abs_diff = 1.11e-16`).

---

## 7. What Remains Open and Outlook for $m_0 \ge 3$

1. **General truncation order $m_0 \ge 3$ at $\kappa = 0$ ($d \ge d_0(m_0) = 28m_0 + 70$):** This remains open. Replacing the exact nested renormalized propagators $\WIG$ by un-nested Padé-Landau propagators $\mathcal M_1, \ldots, \mathcal M_{m_0-1}$ leaves an $O(1)$ nesting mismatch
   $$
   \mathcal L_{\mathrm{nest}, m} := -\tfrac{1}{N}\hat S_m^+ R_{m+1}\mathcal L_{\mathrm{mod}, m+1}\mathcal M_{m+1}^{-1}\hat S_{m+1}^-.
   $$
   A natural candidate strategy is to invert the mismatch by a Neumann series for $T_m := -\frac{1}{N}\mathcal M_m^{-1}\mathcal L_{\mathrm{nest}, m}$ in a scaled Sobolev norm $\sum_{\ell=0}^L N^{-\ell/3}\|\nabla^\ell u\|$, where Airy smoothing provides a heuristic gain of $N^{-1/3}$ per iteration, together with the analogues of Lemma 3(ii) and Lemma 4 for higher $m$. Making the iterated complex contour deformations and off-diagonal term-by-term bounds rigorous for all $m \le m_0$ (as in arXiv:2511.10778 Section 6.2) requires substantial further work and is not proved here.
2. **Non-radial $\Vc \in C^\infty_c(\R^d)$ with $\V|_H \equiv 0$ on some hyperplane $H$ through $0$:** For example $\Vc = \partial_{x_1}^2\phi$, where the ellipticity lower bound (9) degenerates faster than $\langle v\rangle^{-3}$ in the $\hat v$-direction along $H^\perp$. Removing this hypothesis in Theorem 2 remains open.
3. **Sharpening the $m_0 = 2$ convergence rate:** Theorem 2 gives $O(N^{-1/48}\mathrm{poly}(\log N))$; optimizing $(\mu_N, M_N, \delta_N)$ or replacing $\mathcal A^{\mathrm{mod}}$ by a higher-order Padé approximant in $\zeta$ should substantially improve the exponent (the 1D experiment suggests rates approaching $1/3$).

---

## References

- M. Duerinckx and C. Le Bihan, *Lenard-Balescu thermalization: rigorous derivation from a toy model*, arXiv:2511.10778 (Nov 2025). (Full LaTeX source `LB-v11.tex` inspected locally.)
- T. Bodineau and P. Le Bris, *Linear Landau equation as a limit of a tagged particle in mean field interaction with a free gas*, arXiv:2602.16440 (Feb 2026). (PDF pp. 1–5 inspected locally.)
- M. Reed and B. Simon, *Methods of Modern Mathematical Physics II: Fourier Analysis, Self-Adjointness*, Theorem X.36' (Nelson's commutator theorem).
- Note on 2026 arXiv hits: `arXiv:2605.27802` and `arXiv:2611.30808` appeared in literature searches and were verified by `ver-anal` (#58) to be unrelated to the $\kappa = 0$ truncated toy hierarchy.
