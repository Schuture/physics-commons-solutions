# [PC-4192] Partial dual obstruction on upper bounds from a reduced coupled four-point bootstrap

### Problem

[PC-4192 · Coupled gluon, graviton, and mixed gluon-graviton bootstrap bounds on G / g_YM^2 in 10D N=(1,0) theories](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4192)

### Which open part does this address?

The question is whether correlated residues in gluon, graviton and mixed four-point amplitudes suffice to bound $G M^2/g_{\rm YM}^2$. In a restricted linearized four-point system with singlet and adjoint positivity, we establish a collective dual upper-bound obstruction across all admissible functionals taken together when the mixed $gggh$ kernel is absent, growing, or of explicit scale-matched $O(1)$ form, and a single-functional obstruction under only a qualitative mixed-kernel hypothesis. Whether all admissible functionals taken together allow arbitrarily large ratios for arbitrary unspecified mixed kernels without scale matching, as well as the full ten-dimensional spinning and physical crossing problem and primal existence at large ratios, remain open.

### Earlier submissions this builds on

None.

### Result

Write $x^2=8\pi G M^2/g_{\rm YM}^2$, with $g_{\rm YM}^2>0$. In the reduced linearized tree-level four-point system of Section 4 (with gap $M>0$, the stated Regge and large-mass kernel assumptions, pole smearings satisfying $\int p^{-2}d|\mu|<\infty$, the specified singlet and adjoint PSD blocks, and the mixed pole relation $g_{\rm YM}\kappa=\sqrt{YH}$), we obtain $c_Y=0$ and $c_G\ge0$ for the pole coefficients (Theorems 1–3). The argument requires $c_{\rm EFT}/g_{\rm YM}^2$ to be independent of $x$ in gap units—covering free coefficients eliminated by the functional and coefficients fixed in absolute units at fixed $M,g_{\rm YM}^2$ or in units of $g_{\rm YM}^2$, while explicitly excluding fixed double-trace ratios $g^{(2)}/(8\pi G)$, which can shift the coefficient of $x^2$. The basic Theorems 2–3 omit the extra $ghgh(+-)\leftrightarrow gghh(+-)$ crossing rule $X_0$; Section 4.2 proves $c_G\ge0$ for the two proposed shifts assuming unchanged $gg$ and $hh$ diagonals, the displayed singlet off-diagonal, and no extra pole from $X_0$, and Section 4.3 (Proposition 1) extends both $c_G\ge0$ and the uniform mixed bound below without pointwise cancellation to non-pointwise spinning $X_0$ kernels $S_{12}=-\alpha\tilde h_X$ above the sharp threshold $A=\frac{|\alpha|\sqrt{n_V\omega}|\kappa_{\Psi_X}|}{D-4}\ge\frac12$ (with explicit $c_G<0$ counterexamples for $0<A<\frac12$).

**Collective obstruction for explicit mixed kernels (Section 4.3).** Under the base system without $X_0$, Section 4.2's two-shift system, and Proposition 1's spinning-$X_0$ system ($A\ge\frac12$), Theorem 4 proves a uniform bound $|c_{\rm mix}|\le C c_G$ across all admissible finite-truncation functionals when the mixed pole row is either absent ($C=0$), grows as $m^r$ ($r>0$) relative to the $O(1)$ diagonals (as for the $k=-1$ $gggh$ pole contour $\oint ds\,s\mathcal M_{gggh}$ of Section 2.2 in the Section 3.2 basis, giving $c_{\rm mix}=0$ and $C=0$), or has an explicit scale-matched $O(1)$ total limit $W_{\rm mix}(b)=P(b)+\int_{(0,1]}\Phi(bp)\,d\mu_{\rm mix}(p)$ with $c_{\rm mix}=\alpha_{\rm mix}\int_{(0,1]}p^{-2}\,d\mu_{\rm mix}(p)$—covering both any continuous $\Phi(z)\to0$ with $z\Phi(z)\in L^1(0,\infty)$ and $\kappa_\Phi=\int_0^\infty z\Phi(z)\,dz\ne0$ (automatic for $O(z^{-7/2})$ Bessel partial waves in $D=10$) and any finite multi-harmonic sum $\Phi(z)=\sum_{j=1}^L w_j z^{q_j} g_{\nu+q_j}(z)$ ($q_j\ge0$) with $\kappa_\Phi=\sum_{j=1}^L w_j\kappa_{D,q_j}\ne0$ for all real $D>4$—giving $C_\Phi=\frac{|\alpha_{\rm mix}|(D-4)}{\sqrt{2}|\kappa_\Phi|}$ (for a single harmonic $w_0 z^q g_{\nu+q}(z)$ in $D=10$: $C_{10,0}=\frac{\sqrt{2}}{2}|\alpha_{\rm mix}/w_0|$ and $C_{10,1}=\frac{15\sqrt{2}}{128}|\alpha_{\rm mix}/w_0|$; at $D=4$, $c_G=c_{\rm mix}=0$ automatically). Consequently (Corollary 2), whenever the simultaneous dual-allowed set contains some $x_*\ge0$ (for free EFT data, $x_*=0$ works), **all admissible functionals taken together** allow every $x\ge\max(x_*,C-x_*)$ and impose no finite upper bound on $x^2$.

**Unspecified or degenerate mixed kernels remain open.** Under only the qualitative detection condition ($W_{\rm mix}\equiv0\Rightarrow c_{\rm mix}=0$) without scale matching, the basic Corollary rules out an upper bound from any single functional, while whether all admissible functionals taken together allow arbitrarily large $x$ remains open; Section 4.3 exhibits explicit $D=10$, $SO(N)$ impact-parameter counterexamples both without scale matching ($W_{\rm mix}(b)=\int g_3(bp)\,p\,d\mu_{\rm mix}(p)$, giving $|c_{\rm mix}|/c_G\propto 1/p_0\to\infty$, $\approx0.251106/p_0$ for $SO(32)$) and at the degenerate boundary $\kappa_\Phi=0$ ($\Phi_{\rm deg}(z)=g_3(z)-\frac{3}{80}z^2 g_5(z)$, giving $|c_{\rm mix}|/c_G\propto\ln(1/p_0)\to\infty$).

For the excluded normalization, Section 4.1 gives a separate check: in $D=10$ for $SO(32)$ with both sets of ratios $g^{(1)}/g_{\rm YM}^2$ and $g^{(2)}/(8\pi G)$ fixed at heterotic values through order four, a combination of four-gluon moments gives $x^2<0.41361045$.

For the unconstrained $SO(32)$ problem allowing decoupled gravity, the planar Type I amplitude realizes $x^2=0$ (this endpoint is specific to $SO(32)$, not $E_8$ or $E_8\times E_8$). The dual results do not establish primal amplitudes at arbitrarily large ratios, and the full ten-dimensional spinning and physical crossing system remains open.

### Claim

Partial result.

### Materials

[Solution](solution.md) and [reproduction guide](README.md).

### Sources used

- M. Boisvert, W. Knop and L. Rastelli, [Where is tree-level heterotic string theory?](https://arxiv.org/abs/2606.09980)
- L.-Y. Chiang, Y.-t. Huang and H.-C. Weng, [Cornering the Heterotic String](https://arxiv.org/abs/2610.12318)
- J. Albert, W. Knop and L. Rastelli, [Where is tree-level string theory?](https://arxiv.org/abs/2406.12959)
