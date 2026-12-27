# PC-004192 revision report

## Result

The revised submission is partial. Write $Y=g_{\rm YM}^2>0$, $H=8\pi G$ and $x^2=HM^2/Y$. Section 4 establishes a dual obstruction in a specified reduced coupled four-point system with $c_{\rm EFT}/Y$ independent of $x$ in gap units (excluding double-trace ratios fixed relative to $H$), both in the base system without $X_0$ and under the two-shift hypotheses of Section 4.2:

* **Collective obstruction with explicit mixed kernels (Section 4.3, Theorem 4 and Corollary 2).** Using $H_{\rm tot}(b)=h_D(b)+h_K(b)+\omega h_C(b)\ge W_a(b)+\tfrac12 W_{gh}^o(b)\ge0$, adjoint PSD and AM–GM yield $|W_{\rm mix}(b)|\le\frac{1}{\sqrt{2}}H_{\rm tot}(b)$ for all $b\ge0$. From Theorem 3, $\int_0^\infty b H_{\rm tot}(b)\,db=(D-4)c_G$ for real $D>4$, while at $D=4$ the logarithmic kernel forces $H_{\rm tot}\equiv0$ and $c_G=0$. Consequently, every admissible finite-truncation functional obeys a uniform bound $|c_{\rm mix}|\le C c_G$ when the mixed pole row is absent ($C=0$), grows as $m^r$ ($r>0$) relative to the $O(1)$ diagonals (including the $k=-1$ $gggh$ pole contour of Section 2.2, giving $c_{\rm mix}=0$ and $C=0$), or has an explicit scale-matched $O(1)$ total kernel $W_{\rm mix}(b)=P(b)+\int_{(0,1]}\Phi(bp)\,d\mu_{\rm mix}(p)$ with $c_{\rm mix}=\alpha_{\rm mix}\int_{(0,1]}p^{-2}\,d\mu_{\rm mix}(p)$ (covering both any continuous $\Phi(z)\to0$ with $z\Phi(z)\in L^1(0,\infty)$ and $\kappa_\Phi=\int_0^\infty z\Phi(z)\,dz\ne0$ and any finite multi-harmonic sum $\Phi(z)=\sum_j w_j z^{q_j} g_{\nu+q_j}(z)$ with $\kappa_\Phi=\sum_j w_j\kappa_{D,q_j}\ne0$ for all real $D>4$, giving $C_\Phi=\frac{|\alpha_{\rm mix}|(D-4)}{\sqrt{2}|\kappa_\Phi|}$; for a single harmonic in $D=10$, $C_{10,0}=\frac{\sqrt{2}}{2}|\alpha_{\rm mix}/w_0|$ and $C_{10,1}=\frac{15\sqrt{2}}{128}|\alpha_{\rm mix}/w_0|$; for $SO(N)$ ($N\ge4$), a $W_1$-free four-channel identity sharpens $C_\Phi$ by $\sqrt{\gamma_N}=\sqrt{4(N-2)/(N^2-8)}$, giving $\sqrt{15/127}\approx0.34367$ for $SO(32)$ without $X_0$ and $\sqrt{620/5247}\approx0.34375$ with Section 4.2's two shifts). Whenever some $x_*\ge0$ satisfies all admissible functionals simultaneously ($x_*=0$ for free EFT data), every $x\ge\max(x_*,C-x_*)$ satisfies all admissible functionals taken together, ruling out infinite-family upper-bound envelopes such as $0\le\varepsilon x^2-x+M_0$ ($\varepsilon\to0^+$); both the ray threshold and the sharp $SO(N)$/$E_8$ constants (including with spinning $X_0$) are analytically attained.
* **Sharpness for unspecified or degenerate mixed kernels (Section 4.3).** Under only the qualitative detection condition ($W_{\rm mix}\equiv0\Rightarrow c_{\rm mix}=0$) without scale matching, only the single-functional obstruction is proved and the collective question remains open. In $D=10$ for $SO(N)$ ($N\ge4$), the scale-mismatched kernel $W_{\rm mix}(b)=\int g_3(bp)\,p\,d\mu_{\rm mix}(p)$ with $c_{\rm mix}=\int p^{-2}\,d\mu_{\rm mix}(p)$ admits an explicit impact-parameter PSD family on $(0,p_0]$ with $|c_{\rm mix}|/c_G=\frac{65536}{10725\sqrt{2(N-2)}\,\pi p_0}\to\infty$ ($\approx0.251106/p_0$ for $SO(32)$). Even within the scale-matched class, the nondegeneracy condition $\kappa_\Phi\ne0$ is necessary: for $\Phi_{\rm deg}(z)=g_3(z)-\frac{3}{80}z^2 g_5(z)$ ($\kappa_\Phi=0$), a dyadic radial construction gives $p_0$-independent $c_G$ and $c_{\rm mix}=\ln(1/p_0)\to\infty$.
* **Excluded normalization (Section 4.1).** For $SO(32)$ in $D=10$ with both sets of heterotic ratios fixed through degree four, the integer combination in Section 4.1 has $c_G=0$ and gives $0.41361044<A/(-B)<0.41361045$ and $x^2\le A/(-B)$ for all allowed spins and continuous $m^2\ge1$.
* **Two crossing shifts and non-pointwise spinning $X_0$ (Sections 4.2–4.3).** Under the stated assumptions on the leading matrix entries and absence of a new pole from $X_0$, Section 4.2 uses a positive singlet test matrix to cancel $h_X$ pointwise, proving $c_G\ge0$ (and Theorem 4 extends $|c_{\rm mix}|\le C c_G$). Section 4.3 (Proposition 1) removes pointwise cancellation via the $b$-moment split $H_P=H_S+H_A$: for any scale-matched spinning kernel $S_{12}=-\alpha\tilde h_X$ ($\kappa_{\Psi_X}\ne0$), whenever $A=\frac{|\alpha|\sqrt{n_V\omega}|\kappa_{\Psi_X}|}{D-4}\ge\frac12$, both $c_G\ge0$ and $|c_{\rm mix}|\le C_\Phi c_G$ hold with zero loss in $C_\Phi$ (and sharper $SO(N)$ factor $\sqrt{\gamma_N/[1-(1-\gamma_N)/(4A^2)]}$, giving $\sqrt{375/2923}\approx0.35818$ for $SO(32)$ at $A=\frac53$), while for every $0<A<\frac12$ in $D=10$ with $\Psi_X=\frac18 z^2 g_5(z)$ an explicit closed-form Sonine–Laplacian construction in full 6-channel $SO(N)$ and 5-channel $E_8$ attains $c_G=8(A-\frac12)<0$. Both Theorem 4 and Proposition 1 extend to finite multi-polarization Hermitian PSD blocks via the Frobenius–PSD inequality $\|W\|_F^2\le\operatorname{tr}(A)\operatorname{tr}(B)$, giving Euclidean-norm constants $\sqrt{\sum C_{\Phi_{ij}}^2}$ and $A_{\rm multi}=\sqrt{\sum A_{rs}^2}$.

## Reproduction

Run from the `submission/` folder using the versions in `requirements.txt`:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 fixed_ratio_certificate.py
python3 prove_nogo.py
python3 audit_nogo.py
python3 audit_fixed_ratio.py
python3 heterotic_and_sumrules.py
python3 crosschecks.py
python3 coupled_bootstrap_numerics.py
python3 verify_certificates.py
python3 verify_certificates.py --series
```

`prove_nogo.py` verifies all color, two-shift, spinning-$X_0$, AM–GM, collective-ray, and $gggh$ residue/kinematic identities symbolically with SymPy, and checks the Green–Bessel identity (max error $2.94\times10^{-39}$), the Laplace–Bessel hypergeometric identity for Theorem 4 (max error $2.94\times10^{-39}$ across $D\in\{4.5,5,6,10\}$, $q\in\{0,1,2,3\}$, and tested $D=10$ multi-harmonic combinations), and the $D=10$ sharpness counterexamples ($h_0(b)=[g_4(b/2)]^2$ max error $2.30\times10^{-41}$, $w_{\rm eq}$ transform max error $4.59\times10^{-41}$, $\kappa_\Phi=0$ antiderivative max error $9.76\times10^{-41}$) at 40 digits with mpmath. `audit_nogo.py` independently audits Sections 4, 4.2, and 4.3 using only the Python standard library. `fixed_ratio_certificate.py` and the read-only standard-library script `audit_fixed_ratio.py` verify Section 4.1. `heterotic_and_sumrules.py`, `crosschecks.py`, `coupled_bootstrap_numerics.py`, and `verify_certificates.py` check the heterotic residues and floating-point diagnostics in Sections 2, 3, 5, and 6.

## Sources

* M. Boisvert, W. Knop and L. Rastelli, [Where is tree-level heterotic string theory?](https://arxiv.org/abs/2606.09980)
* L.-Y. Chiang, Y.-t. Huang and H.-C. Weng, [Cornering the Heterotic String](https://arxiv.org/abs/2610.12318)
* J. Albert, W. Knop and L. Rastelli, [Where is tree-level string theory?](https://arxiv.org/abs/2406.12959)
* Software tools: Python 3.10.19, SymPy 1.14.0, mpmath 1.3.0, NumPy 2.2.6, SciPy 1.15.3, CVXPY 1.7.5, CLARABEL 0.11.1.

## Remaining questions

Whether all admissible functionals taken together allow arbitrarily large $x$ for arbitrary unspecified mixed kernels without scale matching remains open. The full ten-dimensional $SO(8)/SO(9)$ spinning partial-wave decomposition, the physical $X_0$ crossing kernel and pole content, a covariant $SO(9)$ singlet projection, and the existence of primal amplitudes at arbitrarily large $x^2$ (or $Y=0,H>0$ for $SO(32)$ or $E_8$) remain open. Higher-point factorization and anomaly constraints lie outside the four-point analysis.
