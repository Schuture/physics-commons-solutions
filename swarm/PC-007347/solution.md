# PC-007347. Total-spin corrections to eigenstate thermalization in an SU(2) spin chain

## Summary

**Partial result.** In a regular paramagnetic bulk window, the smooth scalar and quadrupole sector means have no leading term linear in $S/L$ for $S=O(1)$ or $S\sim\sqrt L$. The projection argument below specifies the assumptions on the thermal traces. With the additional hypotheses for diagonal ETH and the initial state in Part I.1, both zero-mean-spin examples of [Murthy et al.](https://arxiv.org/abs/2206.05310) then give at most $O(1/L)$ time-average discrepancies. This conclusion concerns the scalar in Supplementary Note 7 as well as the main-text quadrupole.

For the **frequency-resolved Kubo–Martin–Schwinger (KMS) relation**, the answer depends on which term is measured. At $S\sim\sqrt L$ the multiplet entropy can give an $L^{-1/2}$ contribution. After the entropy and Clebsch–Gordan (CG) subtractions, the finite-size data disfavour a leading $L^{-1/2}$ residual in that regime. They do **not** establish the proposed powers $2,3/2,1$ of the dynamical residual. All 115 rows and 88 fit entries are given in Part II.3, Tables B and C. The formal standard errors of the fitted exponents range from 0.30 to 16.72 (median 1.02). For $B$ at $\beta=0$ in $[1,3]$ the rescaled values cluster only at small $S/L$ (Table B). Off-diagonal distribution tests at $L\le20$ do not decide asymptotic Gaussianity.

We use the periodic spin-$1/2$ chain of [Patil and Rigol](https://arxiv.org/abs/2503.01846),
$$
H=-\sum_{i=1}^{L}\vec S_i\cdot\vec S_{i+1}
 -\lambda\sum_{i=1}^{L}\vec S_i\cdot\vec S_{i+2},\qquad \lambda=3 .
$$
With $\vec S_i=\vec\sigma_i/2$ this is twice the Hamiltonian in [Noh et al., Eq. (21)](https://arxiv.org/pdf/2507.07249#page=5) at their $\lambda=0.25$, $J=1$. Throughout, $\beta=\beta_{\rm Noh}/2$ and $\Omega=2\Omega_{\rm Noh}$. We separate spin counting and the previously studied entropy effects (see also [Jindal and Hosur](https://arxiv.org/abs/2605.30798)) from spin dependence of the reduced matrix elements.

### Which scalings are supported?

Here fixed $S$ means allowed spin away from a forbidden CG channel and fixed $s$ means $0<s=S/L<1/2$ in an interior bulk window. Entries are orders or upper bounds. Purely kinematic terms and conditional predictions are distinguished from finite-size measurements.

| Quantity and status | Fixed $S$ | $S=y\sqrt L$, fixed $y>0$ | Fixed $s$ |
|---|---:|---:|---:|
| Scalar spin dependence relative to $S=0$, regular sector projection | $O(L^{-2})$ | $O(L^{-1})$ | $O(1)$ |
| Rank $k\ge1$ reduced diagonal mean, same assumptions | $O(L^{-k})$ | $O(L^{-k/2})$ | $O(1)$ |
| Negative log difference of the infinite-temperature multiplet count, relative to the bulk slope at the limiting density | $O(1)$ | $O(L^{-1/2})$ | $O(L^{-1})$ |
| CG shift in the channels of Eq. (12), $m=q=0$ | $O(1)$ | $O(L^{-3/2})$ | $O(L^{-3})$ |
| Logarithmic derivative of the integrated weight, maximal local spin change in Eq. (9) | $O(L^{-2})$ | $O(L^{-3/2})$ | $O(L^{-1})$ |
| Frequency-resolved residual **if** the regularity and symmetry conditions in Part I.3 hold | $O(L^{-2})$ | $O(L^{-3/2})$ | $O(L^{-1})$ |
| Residual exponent and limiting off-diagonal distribution from ED | unresolved | unresolved | unresolved |

---

## Part I. Analytic results

### 1. Theorem 1. Spin projection and the diagonal ETH function

**Statement.** For a fixed-rank local tensor in a regular bulk window satisfying (3) and the tail condition below, the spin-dependent part of a scalar sector mean is $O((1+S)^2/L^2)$ for $S\le C\sqrt L$. At nonzero rank the reduced sector mean is $O((S/L)^k)$ on allowed spins in this range. Equations (4) and (6) give the more precise forms. Assumptions about individual eigenstates enter separately.

**What is being projected.** For even $L$ write the Hilbert space as a sum of spin representations $V_S$ tensored with multiplicity spaces $W_S$,
$$
 \mathcal H=\bigoplus_S V_S\otimes W_S,\qquad
 \dim V_S=2S+1,\qquad
 \dim W_S=D_S(L)=\frac{2S+1}{L/2+S+1}\binom{L}{L/2+S}.
$$
Let $m$ denote the eigenvalue of $S^z$. For a local spherical tensor of fixed rank $k$ we use
$\langle\alpha',m'|T^{(k)}_q|\alpha,m\rangle=\langle S',m'|S,m;k,q\rangle\,t_{\alpha'\alpha}$.
Here $\alpha$ labels the multiplet, including its spin and multiplicity index. Set
$$
 Z(\phi)=\operatorname{Tr}e^{-\beta H+i\phi S^z},\quad
 Z_k(\phi)=\operatorname{Tr}\!\left[T^{(k)}_0 e^{-\beta H+i\phi S^z}\right],
 \quad\chi_S^{(k)}(\phi)=\sum_{m=-S}^S
 \langle S,m|S,m;k,0\rangle e^{im\phi}.
$$
For allowed spins $2S,2S'\ge k$,
$$
 \frac1\pi\int_0^{2\pi}\sin^2(\phi/2)
  \overline{\chi_S^{(k)}(\phi)}\,\chi_{S'}^{(k)}(\phi)\,d\phi
 =\delta_{SS'}. \tag{1}
$$
Indeed, replace $e^{im\phi}$ by the Wigner matrix $D^S_{mm}(g)$ and integrate over normalized SU(2) Haar measure. Schur orthogonality and $\sum_m|\langle S,m|S,m;k,0\rangle|^2=(2S+1)/(2k+1)$ give $\delta_{SS'}/(2k+1)$. For a rotation by $\phi$ about an axis at polar angle $\theta$, the sum factors as $P_k(\cos\theta)\chi_S^{(k)}(\phi)$ by the tensor rotation law. The axis average of the squared Legendre polynomial is $1/(2k+1)$, leaving (1). Inserting the trace expansion now gives
$$
 T^{(k)}(\beta,S):=
 \frac{\sum_{\alpha\in S}e^{-\beta E_\alpha}t_{\alpha\alpha}}
      {\sum_{\alpha\in S}e^{-\beta E_\alpha}}
 =
 \frac{\int_0^{2\pi}\sin^2(\phi/2)\overline{\chi_S^{(k)}(\phi)} Z_k(\phi)\,d\phi}
      {\int_0^{2\pi}\sin^2(\phi/2)\overline{\chi_S^{(0)}(\phi)} Z(\phi)\,d\phi}.
 \tag{2}
$$
The rank-zero *character* in the denominator uses the identity, regardless of the observable. The numerical check of (1) covers four consecutive allowed spins per rank $k=0,\dots,4$ with maximum error below $10^{-13}$ (`su2_eth_analytic.py`).

**Regularity hypotheses.** Use a paramagnetic bulk region with a nondegenerate central saddle. For the subextensive estimates take $S\le C\sqrt L$ with fixed $C$. Assume the following expansions uniformly near $\phi=0$, with $A_L=\langle (S^z)^2\rangle_\beta=L\chi_s$ and $\chi_s$ bounded above and away from zero. The susceptibility here is with respect to a dimensionless spin field.
$$
\begin{aligned}
 \ln[Z(\phi)/Z(0)]&=-A_L\phi^2/2+O(L\phi^4),\\
 Z_k(\phi)/Z(\phi)&=c_k(i\phi)^k+O(\phi^{k+2}),\qquad k\ge1,\\
 Z_0(\phi)/Z(\phi)&=o_0+o_2\phi^2+O(\phi^4).
\end{aligned} \tag{3}
$$
The local coefficients are bounded in $L$. The endpoint at $2\pi$ is related by periodicity. Assume that outside these neighborhoods both traces divided by $Z(0)$ are exponentially small. These are sufficient saddle hypotheses. Short-range connected correlations motivate the cumulant bounds, but finite susceptibility alone does not supply all the hypotheses.

Rotational invariance gives $\operatorname{Tr}[T^{(k)}_0 e^{-\beta H}(S^z)^n]=0$ for $n<k$, since a product of $n$ vectors has rank at most $n$. A $\pi$ rotation reversing $S^z$ fixes the parity. Thus $c_k=\langle T^{(k)}_0(S^z)^k\rangle_{\beta,c}/k!$ and $o_2=-\operatorname{cov}_\beta(T^{(0)}_0,(S^z)^2)/2$. For a spatial average of translates the same reasoning applies by linearity.

**Scalar.** With $x=S+1/2$, $\chi_S^{(0)}=\sin(x\phi)/\sin(\phi/2)$. Equation (2) is even under the formal reflection $x\mapsto-x$ because both integrals change sign. Evenness by itself would not exclude dependence on $|x|$. The width of the saddle matters. At either endpoint the leading denominator is proportional to
$\int_0^\infty\phi\sin(x\phi)e^{-A_L\phi^2/2}d\phi=\sqrt{\pi/(2A_L)}(x/A_L)e^{-x^2/(2A_L)}$.
Inserting $\phi^2$ by $-\partial_x^2$ gives a ratio $3/A_L-x^2/A_L^2$. The constant $o_0$ cancels exactly in the difference. The next terms in the measure, trace and response change that difference by $O(L^{-2})$, uniformly for bounded $x/\sqrt L$ (use $|\sin(x\phi)|\le x|\phi|$ for the remainders). Hence
$$
 T^{(0)}(\beta,S)
 =o_0+\frac{3o_2}{A_L}-\frac{o_2 S(S+1)}{A_L^2}+O(L^{-2}).
 \tag{4}
$$
Here $x^2-S(S+1)=1/4$ is absorbed in the error. Subtracting the $S=0$ result rules out a term with nonvanishing coefficient multiplying $S/L$, including at fixed spin. The $S/L^2$ in the Casimir term is one power of $L$ smaller. The displayed error is comparable to the spin term for fixed $S$, so (4) need not determine its coefficient in that limit.

**Nonzero rank.** For clarity, the finite-$S$ factor in the saddle calculation can be obtained without a continuum approximation to the CG sum. Put $z=\cos(\phi/2)$, $n=2S$, $U_n(z)=\chi_S^{(0)}(\phi)$ and
$\mathcal P_k(S)=2^{-k}\sqrt{\prod_{j=1}^k[(2S+1)^2-j^2]}$.
The useful identity is
$$
 \chi_S^{(k)}(\phi)
 =\frac{(i\sin(\phi/2))^k}{2^k\mathcal P_k(S)}
 \frac{d^k U_n}{dz^k}. \tag{5}
$$
To see this, pair $m$ and $-m$ using CG parity. The Fourier sum vanishes to order at least $k$ at both endpoints by rank selection. Dividing by $(i\sin(\phi/2))^k$ leaves a polynomial in $z$ of degree $n-k$. By (1) these polynomials are orthogonal for weight $(1-z^2)^{k+1/2}$, so they are proportional to $U_n^{(k)}$ (the $k$th derivative, see [DLMF 18.9.19](https://dlmf.nist.gov/18.9#E19)). Comparing the highest Fourier coefficient $\langle S,S|S,S;k,0\rangle=\sqrt{\prod_{j=1}^k (n+1-j)/(n+1+j)}$ fixes the constant.

Here is a way to keep track of the saddle error even for fixed $S$. Write $w(z)=\sqrt{1-z^2}$ and $W(z)=e^{4A_L(z-1)}+e^{-4A_L(z+1)}$. To leading order we may replace $Z/Z(0)$ by $W$ and
$$
 \frac{Z_k}{Z(0)(2i\sin(\phi/2))^k}
 \quad\text{by}\quad c_k\frac{W^{(k)}(z)}{(4A_L)^k}.
$$
Near $z=1$ the exponential matches the Gaussian to relative order $O(L\phi^4)$ on the saddle scale and the local factor has error $O(\phi^2)$. At the other endpoint the sign is $(-1)^k$. With (5), integrate by parts $k$ times using
$$
 (-1)^k\frac{d^k}{dz^k}\big[(1-z^2)^k w(z) U_n^{(k)}(z)\big]
 =4^k\mathcal P_k(S)^2\,w(z)U_n(z).
$$
This follows by successively differentiating the Chebyshev equation $(1-z^2)U_n''-3zU_n'+n(n+2)U_n=0$ and writing it in divergence form. The boundary terms vanish. In fact the leading projected ratio is
$$
 \frac{c_k}{\mathcal P_k(S)\,(4A_L)^k}
 \frac{\int_{-1}^1 w(1-z^2)^k U_n^{(k)} W^{(k)}\,dz}
      {\int_{-1}^1 wU_n W\,dz}
 =\frac{c_k\mathcal P_k}{A_L^k}.
$$

For the error, $|U_n^{(k)}(z)|\le U_n^{(k)}(1)=(n+1)4^k\mathcal P_k^2/(2k+1)!!$ on $[-1,1]$, from the nonnegative Fourier coefficients of the Gegenbauer polynomial. Inserting the extra $\phi^2+L\phi^4$ under a Gaussian envelope in the numerator gives an error of $O((n+1)\mathcal P_k A_L^{-k-5/2})$ after normalization by $Z(0)$. The normalized denominator is of order $(n+1)A_L^{-3/2}$ with relative error $O(L^{-1})$. We obtain
$$
 T^{(k)}(\beta,S)
 =\frac{\mathcal P_k(S)}{A_L^k}\left[c_k+O(L^{-1})\right],
 \qquad 2S\ge k,\quad S\le C\sqrt L. \tag{6}
$$
Equation (6) gives $O(L^{-k})$ at fixed allowed spin and $O(L^{-k/2})$ at $S\sim\sqrt L$. If $c_k=0$ the bound gains another power of $1/L$. A forbidden diagonal channel has zero physical matrix element. The exact polynomial checks in `su2_eth_analytic.py` cover $k\le4$, $S\le6$. The separate Gaussian projection check at $L=1600$, $S=40$ gives ratios to $\mathcal P_k/A_L^k$ of $1.000000,1.000208,1.000625,1.001251$ for $k=1,2,3,4$.

**Extensive spin and energy resolution.** At $S=sL$ away from saturation a bounded local diagonal expectation at $m=S$ divided by the highest-weight CG coefficient gives an $O(1)$ bound, since this coefficient tends to one. A smooth fixed-density value with $O(1/L)$ saddle corrections requires a regular tilted saddle at field $h$ with $\partial_h [L^{-1}\ln Z(\beta,h)]=s$ in the large-$L$ limit, where the field couples as $+hS^z$. The central expansion in (3) is not used there.

For a microcanonical interpretation, one may insert a smooth invariant energy filter in the trace in place of $e^{-\beta H}$. Equations (1)–(2) and the power counting go through if (3) and endpoint suppression hold for the filtered traces. Equivalently, using canonical means requires control of the joint energy and spin saddle to the indicated orders. A generic $O(1/L)$ equivalence of ensembles by itself would not resolve an $O(L^{-2})$ fixed-spin effect. No trace calculation alone bounds eigenstate-to-eigenstate scatter.

**Checks for the chain.** At $\beta=0$ the full-sector scalar $A$ of Part II gives $[3L/4-S(S+1)]/[\sqrt3 L(L-1)]$. The $m=0$ expectation of $B$ is $-S(S+1)/[\sqrt6 L(L-1)]$, or $2\mathcal P_2(S)/[\sqrt6 L(L-1)]$ after division by the diagonal CG coefficient for $S\ge1$. These full traces follow from pair permutation symmetry and were given for $m=0$ by [Patil and Rigol, Eqs. (12)–(13) and Appendix C](https://arxiv.org/pdf/2503.01846#page=4). They agree with (4) and (6). In particular the full trace scalar discrepancy against the singlet is $\sqrt3/[4(L-1)]$ at $\beta=0$. Part II selects only some momenta.

For $\lambda=3$, the periodic ten-site trace in `analytic_results.json` gives
$$
 \chi_s=\tfrac14+\tfrac12\beta+\tfrac38\beta^2+O(\beta^3),\qquad
 c_2^{(B)}=\frac1{8\sqrt6}\left(1+\tfrac{15}4\beta+\tfrac{43}8\beta^2+O(\beta^3)\right).
$$
The same cluster evaluated with untruncated Boltzmann weights gives $c_2^{(B)}/\chi_s^2=0.81650,0.79168$ and $-o_2^{(A)}/\chi_s^2=-0.57735,-0.51327$ at $\beta=0,0.1$, respectively. These are finite-cluster checks.

**Consequence for the assumption of Murthy et al.** Write $L=N$ and $S=s_\alpha$. Murthy et al. give **two** examples of a possible $L^{-1/2}$ discrepancy at zero mean spin. Both assume a nonzero coefficient of $S/L$ for suitable operators and systems.

* **Scalar ($k=0$).** In [Supplementary Note 7, Eqs. (S64)–(S66)](https://arxiv.org/pdf/2206.05310#page=17) the Clebsch–Gordan (CG) coefficient is one. A linear term contributes $O(L^{-1/2})$ to the zero-field thermal average, where $S$ is typically of order $\sqrt L$, but only $O(L^{-1})$ to a time average concentrated at $S=O(1)$. This is the proposed deviation in (S66). In Eq. (4) the first spin dependence is instead proportional to $S(S+1)/L^2$ to the displayed accuracy.
* **Quadrupole ($k=2$).** In the [main text, Eqs. (20)–(23)](https://arxiv.org/pdf/2206.05310#page=4), a state within a multiplet of spin of order $\sqrt L$ has zero dipole but a nonzero quadrupole. An order-one CG factor would transmit a linear reduced element to the time average, while the isotropic thermal average vanishes. Equation (6) gives $\mathcal P_2(S)/L^2=O(L^{-1})$ at this spin.

Thus Theorem 1 addresses **both** proposed linear terms under its regularity hypotheses. It does not exclude the mechanisms considered by Murthy et al. outside that regime. Part II.1 tests their spin dependence using $A$ and $B$.

**From sector means to time averages.** Assume the diagonal ETH errors contribute at most $O(L^{-1})$ to the averages, and that coherences between distinct degenerate multiplets do not contribute. Allow coherences in $m$ within a multiplet. At zero mean spin, $\langle S(S+1)\rangle=\sum_a\operatorname{var}(S_a)=O(L)$ for the stipulated approximate microcanonical states. This second-moment bound permits tails beyond $O(\sqrt L)$. Use Eqs. (4) and (6) where $S\le C\sqrt L$ and require either support there or a uniform continuation of the corresponding $O((1+S)^2/L^2)$ bound for the spin-dependent scalar and quadrupole on the tails. The zero-field thermal scalar can also be obtained directly from the unprojected trace.

Match the mean energies and take $\operatorname{var}(E)=O(L)$ for both averages. Require a bounded second derivative of the spin-independent scalar term with respect to $E/L$ in the occupied window. The scalar's spin-independent part then contributes a mismatch of at most $O(L^{-1})$ by Taylor expansion in $E/L$. The spin-dependent part is bounded on average by $O(\langle 1+S(S+1)\rangle/L^2)=O(L^{-1})$. The same bound controls the quadrupole, since for fixed $q$ the CG matrix within a multiplet has at most one entry per row and column and norm at most one. These are bounds for the two examples. The stronger $O(L^{-k/2})$ estimate for higher ranks needs control of the corresponding higher spin moments. For rank one the $q=0$ diagonal CG coefficient vanishes at fixed $m=0$. Zero *mean* magnetization alone does not imply that cancellation for every state.

---

### 2. Theorem 2. Infinite-temperature integrated weights

For a tensor with Hermitian $q=0$ component and $S'\ne S$ define the nonnegative, symmetrically normalized weight
$$
 \bar G^{(k)}(S,S')=
 \frac{\sqrt{(2S'+1)/(2S+1)}}{\sqrt{D_S(L)D_{S'}(L)}}
 \sum_{\alpha\in S,\ \alpha'\in S'}|t_{\alpha'\alpha}|^2. \tag{7}
$$
Hermiticity gives $|t_{\alpha\alpha'}|=\sqrt{(2S'+1)/(2S+1)}|t_{\alpha'\alpha}|$. The weight thus uses the magnitude of the product of reduced elements in the two directions. The spin prefactor depends on the Wigner–Eckart convention. For a local tensor on $\ell$ sites with subsystem spins $j\to j'$ and bath spin $J$, the contribution for one pair of subsystem multiplicity indices is
$$
 \bar G^{(k)}_{j,j'}=
 \frac{\sqrt{(2S+1)(2S'+1)}\,|t_A^{\rm Edm}|^2}{\sqrt{D_S(L)D_{S'}(L)}}
 \sum_J D_J(L-\ell)
 \begin{Bmatrix} j'&S'&J\\ S&j&k\end{Bmatrix}^{\!2}. \tag{8}
$$
Here the subsystem reduced element in the Edmonds convention is $\sqrt{2j'+1}$ times the one in Part I.1. To obtain (8), use the coupled subsystem-bath basis in the sum of squares in (7), which is invariant under changes of multiplicity basis. The squared recoupling coefficient in the Edmonds convention is $(2S'+1)(2S+1)$ times the squared $6j$ symbol. The tensor acts as the identity on the bath. Sum (8) over contributing subsystem indices. At $S'=S$ this procedure includes the diagonal and cannot by itself isolate the off-diagonal weight.

**Maximal local spin change.** For $S'=S+k$, $\ell=k$ and $j=j'=k/2$ only $J=\bar S=S+k/2$ is allowed. In the [Racah sum](https://dlmf.nist.gov/34.4#E2) only the index $2S+2k$ survives, giving $6j$ squared equal to $1/[(2k+1)(2S+k+1)]$. Using the exact multiplicities in (8) then yields
$$
 \bar G^{(k)}(S,S+k)=
 \frac{|t_A^{\rm Edm}|^2}{2k+1}
 \frac{\prod_{r=1}^k\sqrt{(L/2+1)^2-(S+r)^2}}{\prod_{r=0}^{k-1}(L-r)}.
 \tag{9}
$$
For a nonzero tensor, differentiating the smooth expression at fixed $k$ gives
$$
\begin{aligned}
 \Gamma_S^{\rm int}
 &=\partial_{\bar S}\ln \bar G^{(k)}
 =-\sum_{r=1}^k \frac{S+r}{(L/2+1)^2-(S+r)^2}\\
 &=-\frac{4k(\bar S+1/2)}{L^2[1-4(\bar S/L)^2]}\,[1+O(L^{-1})] .
\end{aligned}\tag{10}
$$
The last form is uniform away from saturation. The same orders apply to admissible centered log differences, as used in `sum_rules_6j`. This gives the powers $2,3/2,1$ in the three regimes **for the integrated quantity in (9)**. For unit squared subsystem weight, the code checks (9) exactly in 153 cases at even $6\le L\le22$ and compares with numerical recoupling up to $L=10^4$. The sums also include other channels for comparison. Equation (10) does not assign a power to every operator at a given frequency.

**Translation sum for the quadrupole.** Let $B_{ij}=3S_i^zS_j^z-\vec S_i\cdot\vec S_j$, $B_{\rm loc}=B_{12}$ and $B_{\rm tot}=\sum_i B_{i,i+1}/\sqrt{6L}$. In the $m=0$ space write $X_{ij}=\Pi_{S+2}B_{ij}\Pi_S$, with spin projectors $\Pi_S$. The same CG factor multiplies every bond in the channel. We have $\sum_{j\ne i}X_{ij}=0$ because the sum projects $3S_i^z S^z-\vec S_i\cdot\vec S$ between spins differing by two. The total generators preserve $S$ and the one-site vector changes it by at most one.

Permutation symmetry of the full trace makes $\operatorname{Tr}(X_{ij}^\dagger X_{ab})$ depend only on whether the pairs are identical, share one site, or are disjoint. Call the three values $N,U,V$. Taking the inner product with the vanishing sum at a shared or unshared site gives $N+(L-2)U=0$ and $2U+(L-3)V=0$. Thus the squared norm of the ring sum is $L[N+2U+(L-3)V]=LN$. Hence $\bar G^{(B_{\rm tot})}=\bar G^{(B_{\rm loc})}/6$ for this channel. The extra $1/\sqrt L$ in the intensive observable $B$ of Part II has no effect on a spin derivative.

### 3. First frequency moment and fine-grained KMS relation

**First moment at $\beta=0$.** For the chain in the summary, keeping $\lambda$ as a parameter, let $X=\Pi_{S+2}O\Pi_S$ at $m=0$ and $\bar S=S+1$. For even $L\ge6$, the normalized first moment $\langle\Omega\rangle=\operatorname{Tr}(X^\dagger[H,X])/\operatorname{Tr}(X^\dagger X)$ is
$$
 \langle\Omega\rangle_{B_{\rm tot}}
 =-\frac{(1+\lambda)(2\bar S+1)}{L-3}
 =\frac{L-1}{2(L-3)}\Delta E_0,\qquad
 \langle\Omega\rangle_{B_{\rm loc}}
 =-\frac{(1+2\lambda)(2\bar S+1)}{L-2},\tag{11}
$$
where $\Delta E_0=-(1+\lambda)(4\bar S+2)/(L-1)$ is the difference of full sector means.

For a derivation, a bond Hamiltonian $-\vec S_a\cdot\vec S_b$ equals $-P_{ab}/2$ plus a constant, with swap $P=P_{ab}$. Only $X^-=(X-PXP)/2$ contributes to its first moment numerator, giving $\operatorname{Tr}[(X^-)^\dagger X^- P]$. For a local pair sharing just one endpoint with this bond, $X^-=\pm Y_i/2$ with $Y_i=X_{ai}-X_{bi}$ for $i\ne a,b$. Let $h=\operatorname{Tr}(Y_i^\dagger Y_i P)$, independent of $i$ and of the bond. All other pairs contribute zero. Summing the Hamiltonian over **all** unordered pairs gives $-(\vec S^2-3L/4)/2$, so for the local operator $2(L-2)h/4=-(2\bar S+1)N$. The chain has two nearest and four next-nearest bonds sharing one endpoint with $B_{12}$, which gives the local formula.

For the unnormalized ring sum, a nearest or next-nearest swap gives $X^-=(Y_i-Y_j)/2$ for the two unmatched neighbors (up to sign). As $\sum_iY_i=0$, permutation symmetry gives $\operatorname{Tr}(Y_i^\dagger Y_jP)=-h/(L-3)$ for $i\ne j$. Each swap contributes $h(L-2)/[2(L-3)]$. Weighting the swaps by the couplings and dividing by $LN$ gives the ring formula. The full $m=0$ check at $L=6,8,10$ and $\lambda=3$ is in `M1_first_moment_check`. Its maximum absolute difference is below $10^{-11}$. The $O(L^{-1})$ spin derivative of the centroid in (11) does not determine a log derivative in a particular frequency bin.

**Fine-grained KMS decomposition.** Fix $m=q=0$, an allowed $d=|\Delta S|>0$, and $\Omega>0$. For an initial multiplet $\alpha$ of spin $S$ and energy $E$, the correlator in channel $a=\pm d$ is
$$
 C_{\alpha}(\omega,a)=2\pi\!\sum_{\alpha'\in S+a}
 |\langle\alpha',0|O|\alpha,0\rangle|^2
 \delta(\omega-E_{\alpha'}+E).
$$
We work with positive coarse-grained correlators $\mathcal C(\omega,a)$. Write $\ell(\Omega,a)=\ln[\mathcal C(+\Omega,a)/\mathcal C(-\Omega,-a)]$. The effective parameter is $[\ell(\Omega,-d)-\ell(\Omega,+d)]/(2d)$, as in [Noh et al., Eq. (26)](https://arxiv.org/pdf/2507.07249#page=6) for $d=2$.

Let $D(E,S)$ count multiplets per unit energy in the selected symmetry sectors, $D_{\sigma,a}=D(E+\sigma\Omega,S+a)$ and
$$
 C_a=\left|\langle S,0;k,0|S+a,0\rangle\,
               \langle S+a,0;k,0|S,0\rangle\right|.
$$
The CGs are real in this convention. Using absolute values keeps the weight positive also for odd $k$. Define the remaining spectral weight $G_{\sigma,a}$ by factoring
$\mathcal C(\sigma\Omega,a)=2\pi C_a \sqrt{D_{\sigma,a}/D(E,S)}\,G_{\sigma,a}$.
The square root arises if the mean squared matrix element has the inverse geometric-mean density normalization, multiplied by the final density in the correlator. Substitution gives the identity
$$
\begin{aligned}
 (\beta\gamma)_{\rm eff}
 &=\underbrace{\frac1{4d}\ln
     \frac{D_{+,-d}D_{-,-d}}{D_{+,+d}D_{-,+d}}}_{-\Sigma_S^{\rm geom}}
   +\underbrace{\left(-\frac1d\ln\frac{C_{+d}}{C_{-d}}\right)}_{\delta_{\rm CG}}
   +R,\\
 R=-\Gamma_S^{\rm KMS}
 &=\frac1{2d}\ln\frac{G_{+,-d}G_{-,-d}}{G_{+,+d}G_{-,+d}} .
\end{aligned} \tag{12}
$$
This is an algebraic decomposition for the chosen normalization. Identifying the estimated $R$ with a derivative of a smooth ETH spectral function is an additional step.

**Entropy.** At infinite temperature the exact multiplet count obeys
$$
\frac{D_{S+1}(L)}{D_S(L)}
 =\frac{2S+3}{2S+1}\frac{L/2-S}{L/2+S+2}.
$$
The bulk value of the negative spin derivative at density $s$ is $\ln[(1+2s)/(1-2s)]$, which vanishes at $s=0$. The negative log difference $-\ln[D_{S+1}(L)/D_S(L)]$ is $O(1)$ at fixed $S$, $(4y-1/y)/\sqrt L+O(L^{-1})$ at $S=y\sqrt L+O(1)$ and $\ln[(1+2s)/(1-2s)]+O(L^{-1})$ at $S=sL+O(1)$. At $y=1/2$ the displayed coefficient vanishes. Counting all magnetic states adds $\ln(2S+1)$ to the entropy and shifts its **negative** derivative by $-2/(2S+1)$. These are counting effects, as in [Noh et al., Appendix B.7, Eqs. (B108)–(B114)](https://arxiv.org/pdf/2507.07249#page=27). They leave the scaling of $\Gamma_s$ open there. Our $R$ uses a specific geometric normalization and a symmetric frequency combination. A finite-window density can also depend on the energy distribution within each sector. The integrated count is not substituted for that density in Table A.

**CG term.** Set $x=S+1/2$. For allowed $m=q=0$ transitions $C_{\pm d}$ is the same function of $u=x\pm d/2$. The [zero-projection $3j$ factorial formula](https://dlmf.nist.gov/34.3#E5) gives, up to a common $k,d$ constant,
$$
 C(u)\ \propto\ \sqrt{4u^2-d^2}\,
 \frac{\prod_{j=0}^{k-1}(u+(k-1)/2-j)^2}{\prod_{r=-k}^{k}(2u+r)}.
$$
Expanding the log gives a constant plus $[k(k+1)-d^2]/(8u^2)+O(u^{-4})$. Consequently
$\delta_{\rm CG}=[k(k+1)-d^2]/(4x^3)+O(x^{-5})$.
At $k=4,d=2$ the leading coefficient is 4. Direct CG evaluation gives $0.25327,0.07064,0.03220$ at $S=3,4,5$. A small asymptotic order does not imply a small shift at those spins.

**Conditional dynamical powers.** In a smooth, positive symmetric ETH weight at fixed $+d$, denote the half-sum and half-difference of the logs at $\pm\Omega$ by $F(e,u)$ and $J(e,u)$, where $e=\bar E/L$ and $u=(\bar S+1/2)/L$. Hermiticity identifies $-d$ with $+d$ at reversed frequency **at the same midpoints**. With $e_\pm=(E\pm\Omega/2)/L$ and $u_\pm=(x\pm d/2)/L$, Eq. (12) then gives
$$
 2dR=\sum_{\sigma=\pm}\big[F(e_\sigma,u_-)-F(e_\sigma,u_+)\big]
     +\sum_{\tau=\pm}\big[J(e_-,u_\tau)-J(e_+,u_\tau)\big].
$$
The odd part cancels at common midpoint energy, but the actual energies differ. For fixed $\Omega,d$ and uniformly bounded derivatives through third order, Taylor expansion at $(E/L,x/L)$ yields
$$
 R=-\frac1L\left(\partial_u F+\frac{\Omega}{d}\partial_e J\right)+O(L^{-3}).
$$
A sufficient extra hypothesis near $u=0$ is $\partial_u F=O(u)$ and $\partial_e J=O(u)$ uniformly in size, as would follow from regular even $F$ and regular odd $J$ in a signed spin variable. This parity does **not** follow from analyticity alone. The hypothesis also excludes an unresolved dependence on $S/\sqrt L$ that would invalidate the expansion. Under it $R=O((S+1/2)/L^2)$ for subextensive spin in the two regimes considered. At fixed positive spin density a bounded smooth derivative gives $O(L^{-1})$. Powers $2,3/2,1$ for the leading decay require nonvanishing leading coefficients. Neither the integrated identities nor the ED fits establish these frequency-resolved conditions, even at $\beta=0$.

---

## Part II. Exact diagonalization and finite-size comparisons

### Methods

We diagonalize even $L=10,12,14,16,18,20$ at $\lambda=3$ in the $m=0$ subspace. To distinguish momentum from tensor rank, write $p=2\pi n_p/L$. We use $n_p=1,\ldots,L/2-1$ with both spin-inversion parities. Reflection relates these to the negative momenta. The special blocks $0,\pi$ are excluded. Reflection followed by complex conjugation permits real matrices. We resolve total spin using the expectation of $\vec S^2$ and rediagonalize it within numerically degenerate energy clusters if needed. The code checks the deviation from $S(S+1)$ against $10^{-6}$. The displayed sector means therefore refer to a **momentum subset**, whereas the exact traces in Part I sum over all momenta.

The independent product-basis calculation in `small_ed_check.py` includes all momenta at $L=8,10$. It checks the basis, Hamiltonian, $\vec S^2$, four operators and the full-sector means at $\beta=0$. Reassembling the spectrum from blocks agrees with direct diagonalization to better than $10^{-10}$ in both cases.

For diagonal averages the translation-invariant operators are normalized as densities. Put $D_{ij}=\vec S_i\cdot\vec S_j$ in this paragraph. The operators with $q=0$ are
$$
\begin{aligned}
 A &=-\frac{1}{\sqrt3 L}\sum_i D_{i,i+1}, &
 B &=\frac{1}{\sqrt6 L}\sum_i(3S_i^z S_{i+1}^z-D_{i,i+1}),\\
 V_1&=\frac1L\sum_i(D_{i,i+1}S^z_{i+2}+S^z_iD_{i+1,i+2}), &
 T_4&=\frac{1}{\sqrt{70}L}\sum_i t_{i,i+1,i+2,i+3}.
\end{aligned}
$$
Their ranks are $0,2,1,4$ respectively. Within a four-site block the matrix element of $t$ in the product basis is $(-1)^r$ if both configurations have $r$ up spins, and zero otherwise. The ED code constructs $\sqrt L$ times these densities. It restores the density normalization for diagonal means and variance ratios. Overall factors cancel in moment ratios, standardized distribution statistics and KMS log ratios at fixed $L$.

### 1. Diagonal ETH

Write $\langle\cdot\rangle_{\beta,S}$ for a Boltzmann average over sampled $m=0$ multiplets at spin $S$, and $Z_S$ for their partition sum. With zero field the scalar thermal average weights each multiplet by $2S+1$. Our scalar and quadrupole probes are
$$
 \Delta A=\left|
 \frac{\sum_S(2S+1) Z_S\langle A\rangle_{\beta,S}}
      {\sum_S(2S+1) Z_S}-\langle A\rangle_{\beta,0}\right|,
 \qquad
 T_2(S)=\frac{\langle B\rangle_{\beta,S}}{\langle S,0|S,0;2,0\rangle}
 \quad (S\ge1).
$$
$T_2(\sqrt L)$ uses linear interpolation in $S(S+1)$ between the neighboring spins. The last column uses $\lfloor L/4\rfloor$, so the density varies slightly.

<!-- BEGIN TABLE DIAGONAL -->

| β | L | ΔA | LΔA | T₂(√L) | LT₂(√L) | T₂(2) | T₂(⌊L/4⌋) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0 | 10 | 0.043301 | 0.4330 | 0.113746 | 1.1375 | 0.049463 | 0.049463 |
| 0.0 | 12 | 0.038860 | 0.4663 | 0.093332 | 1.1200 | 0.034615 | 0.071920 |
| 0.0 | 14 | 0.032789 | 0.4590 | 0.077786 | 1.0890 | 0.025070 | 0.052043 |
| 0.0 | 16 | 0.028809 | 0.4609 | 0.066858 | 1.0697 | 0.019132 | 0.066858 |
| 0.0 | 18 | 0.025431 | 0.4578 | 0.058327 | 1.0499 | 0.014959 | 0.052347 |
| 0.0 | 20 | 0.022791 | 0.4558 | 0.051772 | 1.0354 | 0.012068 | 0.063645 |
| 0.1 | 10 | 0.050991 | 0.5099 | 0.111340 | 1.1134 | 0.047072 | 0.047072 |
| 0.1 | 12 | 0.044846 | 0.5381 | 0.091232 | 1.0948 | 0.033231 | 0.069921 |
| 0.1 | 14 | 0.037514 | 0.5252 | 0.076192 | 1.0667 | 0.024240 | 0.050737 |
| 0.1 | 16 | 0.032726 | 0.5236 | 0.065464 | 1.0474 | 0.018551 | 0.065464 |
| 0.1 | 18 | 0.028649 | 0.5157 | 0.057052 | 1.0269 | 0.014514 | 0.051140 |
| 0.1 | 20 | 0.025561 | 0.5112 | 0.050593 | 1.0119 | 0.011716 | 0.062282 |

<!-- END TABLE DIAGONAL -->

The following effective exponents use **unweighted** log-linear fits to $L=12,14,16,18,20$. The errors measure regression scatter. Corrections such as $\mathcal P_2(\sqrt L)/L=1+O(L^{-1/2})$ can affect the slopes.

<!-- BEGIN TABLE DIAGFITS -->

| β | ΔA | T₂(√L) | T₂(2) |
| --- | ---: | ---: | ---: |
| 0.0 | 1.038 ± 0.011 | 1.153 ± 0.005 | 2.061 ± 0.006 |
| 0.1 | 1.095 ± 0.011 | 1.154 ± 0.003 | 2.041 ± 0.006 |

<!-- END TABLE DIAGFITS -->

Both probes here address the proposed linear term of [Murthy et al.](https://arxiv.org/abs/2206.05310). The scalar compares the thermal spin mixture with a singlet sector as in Supplementary Note 7, Eqs. (S64)–(S66). The quadrupole probes the reduced element at the spin scale of their main-text Eqs. (20)–(23). The fitted powers for these two probes are closer to 1 than to $1/2$. They are finite-size tests of the spin dependence, using canonical averages at common $\beta$ in the sampled momentum sectors. They do not simulate the initial states, enforce equality of mean energy between the ensembles at finite $L$, or measure individual time averages. At $L=20$ the ratio $T^{(2)}(0.1)/T^{(2)}(0)=0.9772$ for $S=\sqrt L$ compares with $0.79168/0.81650\simeq 0.9696$ from the finite-cluster coefficients.

**Matching the scalar mean energy.** To check how much the common-$\beta$ choice matters for the scalar example, keep the thermal mixture fixed. Reweight the singlet sector at $\beta_0$ chosen so that $\langle H\rangle_{\beta_0,0}=\langle H\rangle_{\rm mix,\beta}$ in the same momentum subset. The left side has derivative $-\operatorname{var}_{\beta_0,0}(H)$. We find the root by bracketing and require an absolute energy mismatch below $10^{-10}$. Replace the singlet entry in $\Delta A$ by $\langle A\rangle_{\beta_0,0}$. At $L=20$, matching lowers $L\Delta A$ from $0.4558$ to $0.2987$ at $\beta=0$ and from $0.5112$ to $0.2774$ at $\beta=0.1$. For $12\le L\le20$ the matched products span $0.2987$–$0.3134$ and $0.2661$–$0.2845$, respectively. The size dependence is compatible with an order-$1/L$ discrepancy in this test. The energy distributions can still differ in their higher moments, and these are ensemble diagnostics.

<!-- BEGIN TABLE MATCH -->

| L | β₀ at β=0 | LΔA matched | β₀ at β=0.1 | LΔA matched |
| --- | ---: | ---: | ---: | ---: |
| 10 | 0.33480 | 0.2664 | 0.68809 | 0.2290 |
| 12 | 0.19062 | 0.3134 | 0.38018 | 0.2661 |
| 14 | 0.13956 | 0.3084 | 0.28030 | 0.2760 |
| 16 | 0.11443 | 0.3095 | 0.23874 | 0.2845 |
| 18 | 0.09802 | 0.3031 | 0.21447 | 0.2799 |
| 20 | 0.08674 | 0.2987 | 0.19947 | 0.2774 |

<!-- END TABLE MATCH -->

**Fluctuations at $L=20$.** Within each $(p,S)$ block, subtract a local linear energy fit from the central 40% of diagonal elements, obtaining the root mean square spread $\sigma_{\rm diag}$. Rescale it by $\sqrt{L D_{\rm DOS}}$, with $D_{\rm DOS}$ the level density estimated on this interval. The variance ratio divides $\sigma_{\rm diag}^2$ by the same-sector off-diagonal mean square at $|\omega|\le0.5$. The table averages the estimates over momenta. Their departures from the Gaussian orthogonal ensemble benchmark of 2 could depend on detrending and on the finite bin width.

<!-- BEGIN TABLE VARIANCE -->

| Op | S | Mean block size | Rescaled spread | Variance ratio |
| --- | ---: | ---: | ---: | ---: |
| A | 0 | 838.2 | 0.1246 | 2.193 ± 0.061 |
| A | 4 | 1162.2 | 0.1143 | 2.165 ± 0.078 |
| A | 5 | 533.1 | 0.1179 | 2.410 ± 0.092 |
| B | 1 | 2100.7 | 0.1059 | 2.167 ± 0.031 |
| B | 4 | 1162.2 | 0.0753 | 2.120 ± 0.053 |
| B | 5 | 533.1 | 0.0751 | 2.438 ± 0.059 |

<!-- END TABLE VARIANCE -->

### 2. Off-diagonal distributions and first moments

In each momentum block, use pairs with $|\bar E-\bar E_0|/L\le0.05$ around the midpoint of the two block mean energies at $\beta=0$, with $\omega=E_{\alpha'}-E_\alpha$ in $[1,8]$ and width $0.25$. Keep bins with at least 20 pairs. For the real entries $v$ compute
$$
 \Gamma_O=\frac{\overline{|v|^2}}{\overline{|v|}^2},\qquad
 \kappa_4=\frac{\overline{|v|^4}}{\overline{|v|^2}^{\,2}}-3.
$$
For a centered real Gaussian these population values are $\pi/2,0$. The common CG factor in a fixed nonzero channel cancels. Average the bin statistics within each block with pair-count weights, then equally over contributing momenta. Errors here and for the variance ratio use the population standard deviation of the block estimates divided by the square root of the number of blocks. They do not include binning or finite-sample bias. The centroid uses **all** transitions between the two spin sectors in each contributing block, divided by the full-sector mean-energy difference $\Delta E_0$.

<!-- BEGIN TABLE OFFDIAGONAL -->

| Op | S | S′ | Pairs | Γ − π/2 | κ₄ | Centroid / ΔE₀ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 0 | 0 | 303,096 | 0.0010 ± 0.0014 | 0.0186 ± 0.0095 | — |
| A | 4 | 4 | 723,760 | 0.0024 ± 0.0013 | 0.0155 ± 0.0062 | — |
| A | 5 | 5 | 172,860 | 0.0029 ± 0.0026 | 0.0268 ± 0.0127 | — |
| B | 1 | 1 | 1,938,879 | 0.0022 ± 0.0004 | 0.0169 ± 0.0022 | — |
| B | 4 | 4 | 723,760 | 0.0042 ± 0.0007 | 0.0238 ± 0.0053 | — |
| B | 5 | 5 | 172,860 | 0.0100 ± 0.0017 | 0.0598 ± 0.0158 | — |
| B | 0 | 2 | 839,426 | 0.0015 ± 0.0006 | 0.0106 ± 0.0023 | 0.55959 |
| B | 4 | 6 | 79,887 | 0.0188 ± 0.0028 | 0.1674 ± 0.0168 | 0.55885 |
| B | 5 | 7 | 7,597 | 0.0305 ± 0.0178 | 0.0854 ± 0.0631 | 0.55900 |
| T4 | 2 | 4 | 1,112,304 | 0.0024 ± 0.0009 | 0.0163 ± 0.0045 | 0.54162 |
| T4 | 4 | 6 | 79,887 | 0.0223 ± 0.0036 | 0.1388 ± 0.0286 | 0.51129 |
| T4 | 5 | 7 | 7,597 | 0.0109 ± 0.0097 | -0.0500 ± 0.0595 | 0.48090 |
| V1 | 0 | 1 | 749,950 | 0.0010 ± 0.0009 | 0.0126 ± 0.0065 | 0.47783 |
| V1 | 4 | 5 | 298,149 | -0.0003 ± 0.0010 | 0.0054 ± 0.0074 | 0.49214 |
| V1 | 5 | 6 | 50,769 | 0.0050 ± 0.0036 | 0.0349 ± 0.0265 | 0.49814 |

<!-- END TABLE OFFDIAGONAL -->

At $L=20$ the three $B$ centroids for $\Delta S=2$ lie within $0.001$ of $19/34\simeq0.55882$ in Eq. (11). For several highly populated bins the distribution statistics are near the Gaussian benchmarks. There are also measurable deviations, particularly $\kappa_4=0.1674\pm0.0168$ at $B(4,6)$. Pooling Gaussians with different variances $v_2$ would produce $3\,\mathrm{var}(v_2)/\mathbb E[v_2]^2$ excess kurtosis. The data do not identify the cause.

For comparison `narrow_bin_gauss_L18` uses width $0.1$, $\omega\in[1,6]$ and at least 15 pairs per bin. At the same energy cut $0.05$ it gives $B$ kurtoses $0.0027\pm0.0090$, $-0.0045\pm0.0153$, $-0.0293\pm0.0111$ and $-0.0058\pm0.0522$ at $(1,1),(4,4),(0,2),(3,5)$, respectively. Size, sectors and frequency interval also change. This comparison cannot isolate a bin-width effect or establish a limiting law.

### 3. Fine-grained KMS diagnostics

**No change of spin.** For $\Delta S=0$ the code averages $\ln[\mathcal C(+\Omega,0)/\mathcal C(-\Omega,0)]/\Omega$ over centers in $[4,10]$ with positive correlators and then over momenta. Entries below are the signed $L(\beta_{\rm eff}-\beta)$ with the block errors multiplied by $L$. Per size the three rows use low spin, nearest integer to $\sqrt L$ and $\lfloor L/4\rfloor$. At $L=16,18$ the last two rows coincide. The `kms_ds0` data contain no exponent fits. Scatter and drift preclude determining a common power from these products.

<!-- BEGIN TABLE SAME -->

| L | S for A | S for B | A, β=0 | A, β=0.1 | B, β=0 | B, β=0.1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 14 | 0 | 1 | 0.115 ± 0.470 | 2.766 ± 0.899 | -0.409 ± 0.236 | 0.679 ± 0.309 |
| 14 | 4 | 4 | 2.580 ± 1.179 | -1.688 ± 2.603 | 3.741 ± 1.442 | -0.170 ± 1.936 |
| 14 | 3 | 3 | 0.518 ± 0.406 | 1.854 ± 0.522 | -0.339 ± 0.590 | -0.790 ± 0.371 |
| 16 | 0 | 1 | 0.685 ± 0.283 | 1.927 ± 0.625 | 0.188 ± 0.138 | 0.497 ± 0.096 |
| 16 | 4 | 4 | 0.139 ± 0.301 | 1.814 ± 0.387 | -0.590 ± 0.418 | 0.778 ± 0.315 |
| 16 | 4 | 4 | 0.139 ± 0.301 | 1.814 ± 0.387 | -0.590 ± 0.418 | 0.778 ± 0.315 |
| 18 | 0 | 1 | 0.777 ± 0.082 | 1.655 ± 0.120 | 0.080 ± 0.021 | 0.524 ± 0.042 |
| 18 | 4 | 4 | 0.565 ± 0.091 | 2.073 ± 0.085 | -0.058 ± 0.073 | 0.417 ± 0.075 |
| 18 | 4 | 4 | 0.565 ± 0.091 | 2.073 ± 0.085 | -0.058 ± 0.073 | 0.417 ± 0.075 |
| 20 | 0 | 1 | 0.802 ± 0.041 | 1.446 ± 0.042 | 0.138 ± 0.014 | 0.475 ± 0.026 |
| 20 | 4 | 4 | 0.780 ± 0.013 | 1.643 ± 0.032 | -0.034 ± 0.014 | 0.365 ± 0.031 |
| 20 | 5 | 5 | 0.714 ± 0.064 | 1.954 ± 0.061 | -0.098 ± 0.077 | 0.321 ± 0.034 |

<!-- END TABLE SAME -->

**Spin-changing channels.** For $d=|\Delta S|>0$, let $R=-\Gamma_S^{\rm KMS}$ denote the residual defined by Eq. (12), with empirical density and correlator estimates below. The rescaled diagnostic is $Q=(L^2/S)R$. A leading $c(S+1/2)/L^2$ would give $Q=c(1+1/(2S))$ even before subleading corrections. We therefore use $Q$ to display the data without requiring an exact collapse.

* Within each momentum block take initial energies within $0.4$ of that block's canonical mean at spin $S$. Use unit-width transition bins at integer frequencies $\pm\Omega$. For each sign of frequency and spin change, average correlators over the initial eigenstates **before** taking logs. Require all four means positive. Average the resulting log combination over usable frequencies in the block, then equally over usable momenta (at least two).
* Pool energies across the sampled positive momenta for the density of multiplets. The reference energy is the pooled mean of the initial energies available for $+d$. At each center require at least ten final levels in **each** of the four pooled bins at $E_{\rm ref}\pm\Omega$ and $S\pm d$. Column `nW` counts centers passing the pooled density test with a finite entropy term. Individual momentum blocks can use fewer. The windows $[1,3]$ and $[4,10]$ admit at most three and seven centers, respectively.
* The code's `exact_DOS_log` uses a **smoothed** density, summing normalized Gaussians of width $1.06\,\mathrm{std}(E)n^{-1/5}$ clipped to $[0.35,1]$ for $n$ pooled levels of a given spin. Subtract the geometric term at the same centers used by each block and the exact CG shift. The residual can include smoothing, binning, momentum selection and logarithm biases. Its reported error is the standard deviation across usable momentum means (divisor $n_p$) divided by $\sqrt{n_p}$. This measures spread across blocks and excludes those systematics and any covariance from the common density estimate.

#### Table A. Decomposition for $T_4$, $d=2$, $\beta=0.1$

“Effective” denotes $(\beta\gamma)_{\rm eff}$. “Mean of logs” instead averages eigenstate log combinations when at least three initial states have all four positive correlators. FD1 denotes $-[\ln D(E_{\rm ref},S+1)-\ln D(E_{\rm ref},S-1)]/2$. “Geometric” and “CG” are the first two terms in Eq. (12). “Effective − FD1” gives the signed quantity stored as `dBG_Noh`. [Noh et al., Sec. V, Fig. 4](https://arxiv.org/pdf/2507.07249#page=7) report a root-mean-square discrepancy. Our signed average, use of different momentum blocks and frequency selection make this a related diagnostic.

<!-- BEGIN TABLE A -->

| Window | L | S | nW | Effective | Mean of logs | FD1 | Geometric | CG | Effective − FD1 | R |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [1,3] | 16 | 3 | 1 | 0.9407 ± 0.0547 | 1.1558 | 0.3738 | 0.4153 | 0.2533 | 0.5669 | 0.2721 ± 0.0547 |
| [1,3] | 18 | 3 | 3 | 0.6620 ± 0.0095 | 0.7098 | 0.2873 | 0.3075 | 0.2533 | 0.3747 | 0.1012 ± 0.0095 |
| [1,3] | 18 | 4 | 3 | 0.8115 ± 0.0192 | 1.1046 | 0.5615 | 0.6368 | 0.0706 | 0.2500 | 0.1040 ± 0.0192 |
| [1,3] | 20 | 3 | 3 | 0.5530 ± 0.0069 | 0.5629 | 0.2291 | 0.2322 | 0.2533 | 0.3239 | 0.0675 ± 0.0069 |
| [1,3] | 20 | 4 | 3 | 0.6613 ± 0.0062 | 0.7067 | 0.4718 | 0.5134 | 0.0706 | 0.1894 | 0.0773 ± 0.0062 |
| [1,3] | 20 | 5 | 3 | 0.9307 ± 0.0115 | 1.1622 | 0.7149 | 0.7984 | 0.0322 | 0.2158 | 0.1001 ± 0.0115 |
| [4,10] | 18 | 3 | 5 | 0.6640 ± 0.0124 | 0.7782 | 0.2873 | 0.3460 | 0.2533 | 0.3767 | 0.0648 ± 0.0124 |
| [4,10] | 20 | 3 | 7 | 0.5979 ± 0.0083 | 0.6147 | 0.2291 | 0.2660 | 0.2533 | 0.3688 | 0.0786 ± 0.0083 |
| [4,10] | 20 | 4 | 5 | 0.7538 ± 0.0060 | 0.8621 | 0.4718 | 0.5554 | 0.0706 | 0.2819 | 0.1278 ± 0.0053 |
| [4,10] | 20 | 5 | 1 | 1.1343 ± 0.1726 | 1.1875 | 0.7149 | 0.8137 | 0.0322 | 0.4194 | 0.2885 ± 0.1726 |

<!-- END TABLE A -->

At $L=20$ in $[1,3]$, the signed discrepancy at $S=3,4,5$ is $0.324,0.189,0.216$. After the two subtractions $R$ is $0.0675,0.0773,0.1001$. The large CG term at $S=3$ contributes to the dip in the original diagnostic. In $[4,10]$ the last point uses only one center and has $R=0.2885\pm0.1726$. The sequence at one size gives little leverage on the large-$L$ behavior.

#### Table B. All 115 spin-changing KMS rows

The table includes all $B$, $V_1$ and $T_4$ rows in `kms_ds_nonzero` at both temperatures and in both windows. The channels in Tables B and C have $d=2$ for $B,T_4$ and $d=1$ for $V_1$. The sign is retained even when $R$ is poorly determined. The $Q$ error multiplies the $R$ error by $L^2/S$.

**Range of the apparent collapse.** For $B$, $\beta=0$, $[1,3]$, the five points with $S/L\le 1/6$ group roughly at $Q=27.95$–$32.48$. This is a descriptive range chosen after inspecting the data. At larger $S/L$, the values at $(L,S)=(16,3),(18,4),(20,5)$ are **41.6, 57.0, 51.7**, respectively. Each uses only one center. The $(20,4)$ point has all three centers and gives $34.67$. These rows preclude extending the grouping to the entire sample. There is no inference of a threshold or of a common scale across operators, temperatures or windows. For instance, $V_1$ shows substantial scatter even at small $S/L$.

![For B, the three high scaled residuals at zero inverse temperature have only one frequency center.](kms_scaled.png)

*Figure 1. All nine low-window points at each temperature for $B$. Open symbols have one retained center. The shading marks the descriptive small-density range.*

<!-- BEGIN TABLE B -->

| Op | β | Window | L | S | S/L | S/√L | nW | R | Q |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 0.0 | [1,3] | 16 | 2 | 0.1250 | 0.500 | 3 | 0.2481 ± 0.0254 | 31.76 ± 3.26 |
| B | 0.0 | [1,3] | 16 | 3 | 0.1875 | 0.750 | 1 | 0.4872 ± 0.0958 | 41.57 ± 8.17 |
| B | 0.0 | [1,3] | 18 | 2 | 0.1111 | 0.471 | 3 | 0.1836 ± 0.0070 | 29.74 ± 1.13 |
| B | 0.0 | [1,3] | 18 | 3 | 0.1667 | 0.707 | 3 | 0.3007 ± 0.0091 | 32.48 ± 0.98 |
| B | 0.0 | [1,3] | 18 | 4 | 0.2222 | 0.943 | 1 | 0.7040 ± 0.0358 | 57.02 ± 2.90 |
| B | 0.0 | [1,3] | 20 | 2 | 0.1000 | 0.447 | 3 | 0.1397 ± 0.0042 | 27.95 ± 0.85 |
| B | 0.0 | [1,3] | 20 | 3 | 0.1500 | 0.671 | 3 | 0.2259 ± 0.0061 | 30.12 ± 0.81 |
| B | 0.0 | [1,3] | 20 | 4 | 0.2000 | 0.894 | 3 | 0.3467 ± 0.0099 | 34.67 ± 0.99 |
| B | 0.0 | [1,3] | 20 | 5 | 0.2500 | 1.118 | 1 | 0.6459 ± 0.0277 | 51.67 ± 2.22 |
| B | 0.0 | [4,10] | 16 | 2 | 0.1250 | 0.500 | 1 | 0.3526 ± 0.1081 | 45.14 ± 13.84 |
| B | 0.0 | [4,10] | 18 | 2 | 0.1111 | 0.471 | 6 | 0.2087 ± 0.0107 | 33.80 ± 1.73 |
| B | 0.0 | [4,10] | 18 | 3 | 0.1667 | 0.707 | 2 | 0.3453 ± 0.0369 | 37.29 ± 3.99 |
| B | 0.0 | [4,10] | 20 | 2 | 0.1000 | 0.447 | 7 | 0.1705 ± 0.0047 | 34.10 ± 0.94 |
| B | 0.0 | [4,10] | 20 | 3 | 0.1500 | 0.671 | 6 | 0.2663 ± 0.0026 | 35.51 ± 0.34 |
| B | 0.0 | [4,10] | 20 | 4 | 0.2000 | 0.894 | 2 | 0.3855 ± 0.0323 | 38.55 ± 3.23 |
| B | 0.1 | [1,3] | 16 | 2 | 0.1250 | 0.500 | 3 | 0.2108 ± 0.0244 | 26.99 ± 3.13 |
| B | 0.1 | [1,3] | 16 | 3 | 0.1875 | 0.750 | 1 | 0.4051 ± 0.0594 | 34.56 ± 5.07 |
| B | 0.1 | [1,3] | 18 | 2 | 0.1111 | 0.471 | 3 | 0.1440 ± 0.0079 | 23.32 ± 1.27 |
| B | 0.1 | [1,3] | 18 | 3 | 0.1667 | 0.707 | 3 | 0.2563 ± 0.0184 | 27.68 ± 1.99 |
| B | 0.1 | [1,3] | 18 | 4 | 0.2222 | 0.943 | 3 | 0.3930 ± 0.0173 | 31.83 ± 1.40 |
| B | 0.1 | [1,3] | 20 | 2 | 0.1000 | 0.447 | 3 | 0.1093 ± 0.0044 | 21.87 ± 0.89 |
| B | 0.1 | [1,3] | 20 | 3 | 0.1500 | 0.671 | 3 | 0.1717 ± 0.0038 | 22.89 ± 0.51 |
| B | 0.1 | [1,3] | 20 | 4 | 0.2000 | 0.894 | 3 | 0.2653 ± 0.0100 | 26.53 ± 1.00 |
| B | 0.1 | [1,3] | 20 | 5 | 0.2500 | 1.118 | 3 | 0.4119 ± 0.0128 | 32.95 ± 1.03 |
| B | 0.1 | [4,10] | 16 | 2 | 0.1250 | 0.500 | 2 | 0.1496 ± 0.0416 | 19.14 ± 5.32 |
| B | 0.1 | [4,10] | 18 | 2 | 0.1111 | 0.471 | 5 | 0.1452 ± 0.0111 | 23.52 ± 1.80 |
| B | 0.1 | [4,10] | 18 | 3 | 0.1667 | 0.707 | 5 | 0.2489 ± 0.0107 | 26.88 ± 1.15 |
| B | 0.1 | [4,10] | 20 | 2 | 0.1000 | 0.447 | 7 | 0.1160 ± 0.0047 | 23.19 ± 0.93 |
| B | 0.1 | [4,10] | 20 | 3 | 0.1500 | 0.671 | 7 | 0.1984 ± 0.0092 | 26.46 ± 1.23 |
| B | 0.1 | [4,10] | 20 | 4 | 0.2000 | 0.894 | 5 | 0.2675 ± 0.0087 | 26.75 ± 0.87 |
| B | 0.1 | [4,10] | 20 | 5 | 0.2500 | 1.118 | 1 | 0.5310 ± 0.1627 | 42.48 ± 13.02 |
| V1 | 0.0 | [1,3] | 14 | 1 | 0.0714 | 0.267 | 3 | 0.0872 ± 0.0816 | 17.10 ± 16.00 |
| V1 | 0.0 | [1,3] | 14 | 2 | 0.1429 | 0.535 | 3 | 0.1339 ± 0.0730 | 13.12 ± 7.16 |
| V1 | 0.0 | [1,3] | 16 | 1 | 0.0625 | 0.250 | 3 | 0.0277 ± 0.0195 | 7.08 ± 4.98 |
| V1 | 0.0 | [1,3] | 16 | 2 | 0.1250 | 0.500 | 3 | 0.1023 ± 0.0207 | 13.09 ± 2.65 |
| V1 | 0.0 | [1,3] | 16 | 3 | 0.1875 | 0.750 | 3 | 0.2205 ± 0.0340 | 18.81 ± 2.90 |
| V1 | 0.0 | [1,3] | 16 | 4 | 0.2500 | 1.000 | 1 | 0.0896 ± 0.1424 | 5.73 ± 9.11 |
| V1 | 0.0 | [1,3] | 18 | 1 | 0.0556 | 0.236 | 3 | 0.0152 ± 0.0130 | 4.93 ± 4.20 |
| V1 | 0.0 | [1,3] | 18 | 2 | 0.1111 | 0.471 | 3 | 0.0649 ± 0.0081 | 10.51 ± 1.31 |
| V1 | 0.0 | [1,3] | 18 | 3 | 0.1667 | 0.707 | 3 | 0.0766 ± 0.0113 | 8.27 ± 1.22 |
| V1 | 0.0 | [1,3] | 18 | 4 | 0.2222 | 0.943 | 3 | 0.1522 ± 0.0188 | 12.33 ± 1.52 |
| V1 | 0.0 | [1,3] | 18 | 5 | 0.2778 | 1.179 | 3 | 0.2888 ± 0.0422 | 18.71 ± 2.74 |
| V1 | 0.0 | [1,3] | 20 | 1 | 0.0500 | 0.224 | 3 | 0.0201 ± 0.0078 | 8.05 ± 3.13 |
| V1 | 0.0 | [1,3] | 20 | 2 | 0.1000 | 0.447 | 3 | 0.0413 ± 0.0059 | 8.27 ± 1.19 |
| V1 | 0.0 | [1,3] | 20 | 3 | 0.1500 | 0.671 | 3 | 0.0679 ± 0.0031 | 9.05 ± 0.42 |
| V1 | 0.0 | [1,3] | 20 | 4 | 0.2000 | 0.894 | 3 | 0.1132 ± 0.0080 | 11.32 ± 0.80 |
| V1 | 0.0 | [1,3] | 20 | 5 | 0.2500 | 1.118 | 3 | 0.1829 ± 0.0126 | 14.63 ± 1.01 |
| V1 | 0.0 | [1,3] | 20 | 6 | 0.3000 | 1.342 | 3 | 0.3268 ± 0.0327 | 21.79 ± 2.18 |
| V1 | 0.0 | [4,10] | 14 | 1 | 0.0714 | 0.267 | 1 | -0.0251 ± 0.2236 | -4.92 ± 43.83 |
| V1 | 0.0 | [4,10] | 14 | 2 | 0.1429 | 0.535 | 1 | 0.7214 ± 0.3257 | 70.70 ± 31.92 |
| V1 | 0.0 | [4,10] | 16 | 1 | 0.0625 | 0.250 | 6 | 0.0759 ± 0.0504 | 19.44 ± 12.89 |
| V1 | 0.0 | [4,10] | 16 | 2 | 0.1250 | 0.500 | 6 | 0.2206 ± 0.0268 | 28.24 ± 3.43 |
| V1 | 0.0 | [4,10] | 16 | 3 | 0.1875 | 0.750 | 3 | 0.2613 ± 0.0476 | 22.30 ± 4.06 |
| V1 | 0.0 | [4,10] | 18 | 1 | 0.0556 | 0.236 | 7 | 0.0614 ± 0.0096 | 19.89 ± 3.11 |
| V1 | 0.0 | [4,10] | 18 | 2 | 0.1111 | 0.471 | 7 | 0.1596 ± 0.0064 | 25.85 ± 1.04 |
| V1 | 0.0 | [4,10] | 18 | 3 | 0.1667 | 0.707 | 7 | 0.2886 ± 0.0224 | 31.17 ± 2.42 |
| V1 | 0.0 | [4,10] | 18 | 4 | 0.2222 | 0.943 | 4 | 0.3760 ± 0.0258 | 30.45 ± 2.09 |
| V1 | 0.0 | [4,10] | 20 | 1 | 0.0500 | 0.224 | 7 | 0.0720 ± 0.0036 | 28.80 ± 1.43 |
| V1 | 0.0 | [4,10] | 20 | 2 | 0.1000 | 0.447 | 7 | 0.1317 ± 0.0064 | 26.33 ± 1.28 |
| V1 | 0.0 | [4,10] | 20 | 3 | 0.1500 | 0.671 | 7 | 0.2168 ± 0.0056 | 28.91 ± 0.75 |
| V1 | 0.0 | [4,10] | 20 | 4 | 0.2000 | 0.894 | 7 | 0.3291 ± 0.0099 | 32.91 ± 0.99 |
| V1 | 0.0 | [4,10] | 20 | 5 | 0.2500 | 1.118 | 4 | 0.4350 ± 0.0235 | 34.80 ± 1.88 |
| V1 | 0.0 | [4,10] | 20 | 6 | 0.3000 | 1.342 | 1 | 0.6997 ± 0.1859 | 46.64 ± 12.39 |
| V1 | 0.1 | [1,3] | 14 | 1 | 0.0714 | 0.267 | 2 | 0.0177 ± 0.0902 | 3.47 ± 17.68 |
| V1 | 0.1 | [1,3] | 14 | 2 | 0.1429 | 0.535 | 3 | -0.0325 ± 0.0775 | -3.19 ± 7.60 |
| V1 | 0.1 | [1,3] | 14 | 3 | 0.2143 | 0.802 | 1 | 0.2414 ± 0.0688 | 15.77 ± 4.50 |
| V1 | 0.1 | [1,3] | 16 | 1 | 0.0625 | 0.250 | 3 | 0.0059 ± 0.0340 | 1.52 ± 8.70 |
| V1 | 0.1 | [1,3] | 16 | 2 | 0.1250 | 0.500 | 3 | 0.0492 ± 0.0219 | 6.30 ± 2.80 |
| V1 | 0.1 | [1,3] | 16 | 3 | 0.1875 | 0.750 | 3 | 0.0610 ± 0.0284 | 5.21 ± 2.42 |
| V1 | 0.1 | [1,3] | 16 | 4 | 0.2500 | 1.000 | 3 | 0.2478 ± 0.0819 | 15.86 ± 5.24 |
| V1 | 0.1 | [1,3] | 18 | 1 | 0.0556 | 0.236 | 3 | 0.0046 ± 0.0105 | 1.48 ± 3.42 |
| V1 | 0.1 | [1,3] | 18 | 2 | 0.1111 | 0.471 | 3 | 0.0139 ± 0.0085 | 2.25 ± 1.37 |
| V1 | 0.1 | [1,3] | 18 | 3 | 0.1667 | 0.707 | 3 | 0.0486 ± 0.0093 | 5.25 ± 1.00 |
| V1 | 0.1 | [1,3] | 18 | 4 | 0.2222 | 0.943 | 3 | 0.0823 ± 0.0174 | 6.67 ± 1.41 |
| V1 | 0.1 | [1,3] | 18 | 5 | 0.2778 | 1.179 | 3 | 0.1171 ± 0.0716 | 7.59 ± 4.64 |
| V1 | 0.1 | [1,3] | 20 | 1 | 0.0500 | 0.224 | 3 | 0.0158 ± 0.0026 | 6.31 ± 1.05 |
| V1 | 0.1 | [1,3] | 20 | 2 | 0.1000 | 0.447 | 3 | 0.0179 ± 0.0017 | 3.59 ± 0.34 |
| V1 | 0.1 | [1,3] | 20 | 3 | 0.1500 | 0.671 | 3 | 0.0282 ± 0.0029 | 3.75 ± 0.38 |
| V1 | 0.1 | [1,3] | 20 | 4 | 0.2000 | 0.894 | 3 | 0.0573 ± 0.0054 | 5.73 ± 0.54 |
| V1 | 0.1 | [1,3] | 20 | 5 | 0.2500 | 1.118 | 3 | 0.1059 ± 0.0123 | 8.48 ± 0.99 |
| V1 | 0.1 | [1,3] | 20 | 6 | 0.3000 | 1.342 | 3 | 0.1931 ± 0.0249 | 12.87 ± 1.66 |
| V1 | 0.1 | [4,10] | 14 | 2 | 0.1429 | 0.535 | 2 | 0.1270 ± 0.0582 | 12.44 ± 5.70 |
| V1 | 0.1 | [4,10] | 16 | 1 | 0.0625 | 0.250 | 3 | -0.0113 ± 0.0536 | -2.90 ± 13.73 |
| V1 | 0.1 | [4,10] | 16 | 2 | 0.1250 | 0.500 | 5 | 0.0292 ± 0.0290 | 3.74 ± 3.71 |
| V1 | 0.1 | [4,10] | 16 | 3 | 0.1875 | 0.750 | 4 | 0.1519 ± 0.0317 | 12.96 ± 2.70 |
| V1 | 0.1 | [4,10] | 18 | 1 | 0.0556 | 0.236 | 6 | 0.0469 ± 0.0233 | 15.20 ± 7.56 |
| V1 | 0.1 | [4,10] | 18 | 2 | 0.1111 | 0.471 | 7 | 0.0939 ± 0.0171 | 15.21 ± 2.77 |
| V1 | 0.1 | [4,10] | 18 | 3 | 0.1667 | 0.707 | 7 | 0.1780 ± 0.0169 | 19.23 ± 1.82 |
| V1 | 0.1 | [4,10] | 18 | 4 | 0.2222 | 0.943 | 5 | 0.1974 ± 0.0280 | 15.99 ± 2.27 |
| V1 | 0.1 | [4,10] | 18 | 5 | 0.2778 | 1.179 | 2 | 0.4553 ± 0.0707 | 29.50 ± 4.58 |
| V1 | 0.1 | [4,10] | 20 | 1 | 0.0500 | 0.224 | 7 | 0.0347 ± 0.0069 | 13.90 ± 2.75 |
| V1 | 0.1 | [4,10] | 20 | 2 | 0.1000 | 0.447 | 7 | 0.0798 ± 0.0032 | 15.96 ± 0.64 |
| V1 | 0.1 | [4,10] | 20 | 3 | 0.1500 | 0.671 | 7 | 0.1310 ± 0.0084 | 17.47 ± 1.12 |
| V1 | 0.1 | [4,10] | 20 | 4 | 0.2000 | 0.894 | 7 | 0.2129 ± 0.0068 | 21.29 ± 0.68 |
| V1 | 0.1 | [4,10] | 20 | 5 | 0.2500 | 1.118 | 7 | 0.3576 ± 0.0326 | 28.61 ± 2.61 |
| V1 | 0.1 | [4,10] | 20 | 6 | 0.3000 | 1.342 | 3 | 0.4926 ± 0.0609 | 32.84 ± 4.06 |
| T4 | 0.0 | [1,3] | 16 | 3 | 0.1875 | 0.750 | 1 | 0.2772 ± 0.0889 | 23.65 ± 7.58 |
| T4 | 0.0 | [1,3] | 18 | 3 | 0.1667 | 0.707 | 3 | 0.1076 ± 0.0153 | 11.62 ± 1.65 |
| T4 | 0.0 | [1,3] | 18 | 4 | 0.2222 | 0.943 | 1 | 0.3831 ± 0.0439 | 31.03 ± 3.56 |
| T4 | 0.0 | [1,3] | 20 | 3 | 0.1500 | 0.671 | 3 | 0.0962 ± 0.0044 | 12.83 ± 0.58 |
| T4 | 0.0 | [1,3] | 20 | 4 | 0.2000 | 0.894 | 3 | 0.1141 ± 0.0104 | 11.41 ± 1.04 |
| T4 | 0.0 | [1,3] | 20 | 5 | 0.2500 | 1.118 | 1 | 0.3313 ± 0.0416 | 26.50 ± 3.33 |
| T4 | 0.0 | [4,10] | 18 | 3 | 0.1667 | 0.707 | 2 | 0.1219 ± 0.0185 | 13.17 ± 1.99 |
| T4 | 0.0 | [4,10] | 20 | 3 | 0.1500 | 0.671 | 6 | 0.1203 ± 0.0043 | 16.03 ± 0.58 |
| T4 | 0.0 | [4,10] | 20 | 4 | 0.2000 | 0.894 | 2 | 0.1333 ± 0.0231 | 13.33 ± 2.31 |
| T4 | 0.1 | [1,3] | 16 | 3 | 0.1875 | 0.750 | 1 | 0.2721 ± 0.0547 | 23.22 ± 4.67 |
| T4 | 0.1 | [1,3] | 18 | 3 | 0.1667 | 0.707 | 3 | 0.1012 ± 0.0095 | 10.93 ± 1.02 |
| T4 | 0.1 | [1,3] | 18 | 4 | 0.2222 | 0.943 | 3 | 0.1040 ± 0.0192 | 8.43 ± 1.56 |
| T4 | 0.1 | [1,3] | 20 | 3 | 0.1500 | 0.671 | 3 | 0.0675 ± 0.0069 | 9.00 ± 0.92 |
| T4 | 0.1 | [1,3] | 20 | 4 | 0.2000 | 0.894 | 3 | 0.0773 ± 0.0062 | 7.73 ± 0.62 |
| T4 | 0.1 | [1,3] | 20 | 5 | 0.2500 | 1.118 | 3 | 0.1001 ± 0.0115 | 8.01 ± 0.92 |
| T4 | 0.1 | [4,10] | 18 | 3 | 0.1667 | 0.707 | 5 | 0.0648 ± 0.0124 | 7.00 ± 1.33 |
| T4 | 0.1 | [4,10] | 20 | 3 | 0.1500 | 0.671 | 7 | 0.0786 ± 0.0083 | 10.48 ± 1.11 |
| T4 | 0.1 | [4,10] | 20 | 4 | 0.2000 | 0.894 | 5 | 0.1278 ± 0.0053 | 12.78 ± 0.53 |
| T4 | 0.1 | [4,10] | 20 | 5 | 0.2500 | 1.118 | 1 | 0.2885 ± 0.1726 | 23.08 ± 13.81 |

<!-- END TABLE B -->

#### Table C. All 88 stored KMS exponent fits

Fit $|R|=aL^{-\alpha}$. The labels `fixed_S`, `fixed_y` and `fixed_s` hold $S$, $y=S/\sqrt L$ and $s=S/L$ fixed. The last two linearly interpolate **signed** $R$ in $S$ between bracketing rows at each $L$, with the two errors combined in quadrature after multiplying by the interpolation weights. No extrapolation is made. A fixed-$S$ series uses the matching row directly. The code fits $\ln |R|$ against $\ln L$ with weights $1/\max(\sigma_R/|R|,10^{-6})^2$. With $n$ sizes, these weights $w_i$ and $\chi^2$ the weighted sum of squared log residuals, the formal slope error is
$$
 {\rm SE}(\alpha)=\left[\frac{\max(1,\chi^2/(n-2))}
 {\sum_i w_i(\ln L_i-\overline{\ln L}_w)^2}\right]^{1/2}.
$$
It assumes uncorrelated inputs. Taking the absolute value can conceal a sign change, and the log error approximation is poor near zero. Spin interpolation, shared sectors and changing frequency coverage correlate the diagnostics. The three predicted powers are **conditional leading powers** from Part I.3, assuming a nonzero coefficient.

**What the fits show.** The 88 stored entries comprise 44 fixed-$S$, 36 fixed-$y$ and 8 fixed-$s$ fits. Of these, 73 use three sizes and 15 use four. Central exponents span $-8.65$ to $5.68$ and the formal SEs span $0.30$ to $16.72$ (median $1.02$). A dagger marks each of 27 cutoff entries with exactly the same data as an earlier fit. The 61 distinct fits still share data. The largest SE occurs for $V_1$, $\beta=0.1$, $[1,3]$, $S=1$ with $L\ge16$, where $\alpha=-8.65\pm16.72$. Including $L=14$ gives $-3.46\pm10.88$. For $T_4$ in $[4,10]$ both temperatures have data only at $L=18,20$, below the three-size minimum.

At fixed $y$, the 23 distinct point estimates range from $0.61$ to $3.88$, all above $0.5$, with formal SEs $0.30$–$2.08$. In 14 of these 23 fits $\alpha-2\,{\rm SE}>0.5$. The fits share data, so the counts have no interpretation as a joint significance test. The $V_1$ estimates at $\beta=0.1$ in $[4,10]$, for example, are near $0.6$–$0.7$ with SEs above $1.4$. The archived fits **disfavour a leading $L^{-1/2}$ dynamical residual at $S\sim\sqrt L$ but do not establish the predicted exponents**. This assessment concerns the residual after the entropy subtraction.

In particular, for $B$, $\beta=0.1$, $[1,3]$, the results are **$3.83\pm0.50$** at $S=3$ (prediction 2), **$3.12\pm0.43$** at $y=0.67$ (prediction 1.5) and **$2.28\pm0.44$** at $s=0.167$ (prediction 1). All three are steeper than the conditional leading powers by several formal SEs. They share the $L=16,S=3$ row with `nW=1`, directly or by interpolation. A finite-size denominator from a first moment does not determine the frequency-resolved residual.

![All 23 distinct fixed-y fits and their formal standard errors. The shortest error bars occur for B in the low window.](kms_fixed_y.png)

*Figure 2. Distinct fixed-$y$ fits in Table C. Vertical guides mark $\alpha=0.5$ and the conditional prediction $1.5$. Sizes increase by two from the first indicated size through $20$.*

<!-- BEGIN TABLE C -->

| Op | β | Window | Fit key | Sizes | n | Predicted α | Fitted α ± SE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 0.0 | [1,3] | `fixed_S=2` | 16, 18, 20 | 3 | 2 | 2.582 ± 0.360 |
| B | 0.0 | [1,3] | `fixed_S=2_L>=16` † | 16, 18, 20 | 3 | 2 | 2.582 ± 0.360 |
| B | 0.0 | [1,3] | `fixed_S=3` | 16, 18, 20 | 3 | 2 | 2.812 ± 0.363 |
| B | 0.0 | [1,3] | `fixed_S=3_L>=16` † | 16, 18, 20 | 3 | 2 | 2.812 ± 0.363 |
| B | 0.0 | [1,3] | `fixed_y=0.50` | 16, 18, 20 | 3 | 1.5 | 1.993 ± 0.304 |
| B | 0.0 | [1,3] | `fixed_y=0.50_L>=16` † | 16, 18, 20 | 3 | 1.5 | 1.993 ± 0.304 |
| B | 0.0 | [1,3] | `fixed_y=0.67` | 16, 18, 20 | 3 | 1.5 | 2.222 ± 0.339 |
| B | 0.0 | [1,3] | `fixed_y=0.67_L>=16` † | 16, 18, 20 | 3 | 1.5 | 2.222 ± 0.339 |
| B | 0.0 | [1,3] | `fixed_y=0.70` | 16, 18, 20 | 3 | 1.5 | 2.068 ± 0.331 |
| B | 0.0 | [1,3] | `fixed_y=0.70_L>=16` † | 16, 18, 20 | 3 | 1.5 | 2.068 ± 0.331 |
| B | 0.0 | [1,3] | `fixed_s=0.167_L>=14` | 16, 18, 20 | 3 | 1 | 1.322 ± 0.314 |
| B | 0.0 | [4,10] | `fixed_S=2` | 16, 18, 20 | 3 | 2 | 2.089 ± 0.521 |
| B | 0.0 | [4,10] | `fixed_S=2_L>=16` † | 16, 18, 20 | 3 | 2 | 2.089 ± 0.521 |
| B | 0.1 | [1,3] | `fixed_S=2` | 16, 18, 20 | 3 | 2 | 2.810 ± 0.457 |
| B | 0.1 | [1,3] | `fixed_S=2_L>=16` † | 16, 18, 20 | 3 | 2 | 2.810 ± 0.457 |
| B | 0.1 | [1,3] | `fixed_S=3` | 16, 18, 20 | 3 | 2 | 3.826 ± 0.497 |
| B | 0.1 | [1,3] | `fixed_S=3_L>=16` † | 16, 18, 20 | 3 | 2 | 3.826 ± 0.497 |
| B | 0.1 | [1,3] | `fixed_y=0.50` | 16, 18, 20 | 3 | 1.5 | 2.321 ± 0.392 |
| B | 0.1 | [1,3] | `fixed_y=0.50_L>=16` † | 16, 18, 20 | 3 | 1.5 | 2.321 ± 0.392 |
| B | 0.1 | [1,3] | `fixed_y=0.67` | 16, 18, 20 | 3 | 1.5 | 3.118 ± 0.431 |
| B | 0.1 | [1,3] | `fixed_y=0.67_L>=16` † | 16, 18, 20 | 3 | 1.5 | 3.118 ± 0.431 |
| B | 0.1 | [1,3] | `fixed_y=0.70` | 16, 18, 20 | 3 | 1.5 | 3.060 ± 0.458 |
| B | 0.1 | [1,3] | `fixed_y=0.70_L>=16` † | 16, 18, 20 | 3 | 1.5 | 3.060 ± 0.458 |
| B | 0.1 | [1,3] | `fixed_s=0.167_L>=14` | 16, 18, 20 | 3 | 1 | 2.281 ± 0.439 |
| B | 0.1 | [4,10] | `fixed_S=2` | 16, 18, 20 | 3 | 2 | 1.847 ± 0.708 |
| B | 0.1 | [4,10] | `fixed_S=2_L>=16` † | 16, 18, 20 | 3 | 2 | 1.847 ± 0.708 |
| V1 | 0.0 | [1,3] | `fixed_S=1` | 14, 16, 18, 20 | 4 | 2 | 3.079 ± 2.419 |
| V1 | 0.0 | [1,3] | `fixed_S=1_L>=16` | 16, 18, 20 | 3 | 2 | 1.087 ± 3.527 |
| V1 | 0.0 | [1,3] | `fixed_S=2` | 14, 16, 18, 20 | 4 | 2 | 3.849 ± 0.965 |
| V1 | 0.0 | [1,3] | `fixed_S=2_L>=16` | 16, 18, 20 | 3 | 2 | 4.086 ± 1.092 |
| V1 | 0.0 | [1,3] | `fixed_S=3` | 16, 18, 20 | 3 | 2 | 4.567 ± 1.748 |
| V1 | 0.0 | [1,3] | `fixed_S=3_L>=16` † | 16, 18, 20 | 3 | 2 | 4.567 ± 1.748 |
| V1 | 0.0 | [1,3] | `fixed_S=4` | 16, 18, 20 | 3 | 2 | 2.687 ± 1.331 |
| V1 | 0.0 | [1,3] | `fixed_S=4_L>=16` † | 16, 18, 20 | 3 | 2 | 2.687 ± 1.331 |
| V1 | 0.0 | [1,3] | `fixed_y=0.50` | 14, 16, 18, 20 | 4 | 1.5 | 3.198 ± 0.810 |
| V1 | 0.0 | [1,3] | `fixed_y=0.50_L>=16` | 16, 18, 20 | 3 | 1.5 | 3.344 ± 0.914 |
| V1 | 0.0 | [1,3] | `fixed_y=0.67` | 16, 18, 20 | 3 | 1.5 | 3.883 ± 1.496 |
| V1 | 0.0 | [1,3] | `fixed_y=0.67_L>=16` † | 16, 18, 20 | 3 | 1.5 | 3.883 ± 1.496 |
| V1 | 0.0 | [1,3] | `fixed_y=0.70` | 16, 18, 20 | 3 | 1.5 | 3.760 ± 1.636 |
| V1 | 0.0 | [1,3] | `fixed_y=0.70_L>=16` † | 16, 18, 20 | 3 | 1.5 | 3.760 ± 1.636 |
| V1 | 0.0 | [1,3] | `fixed_s=0.167_L>=14` | 16, 18, 20 | 3 | 1 | 2.929 ± 1.623 |
| V1 | 0.0 | [1,3] | `fixed_s=0.200_L>=14` | 16, 18, 20 | 3 | 1 | 1.755 ± 1.018 |
| V1 | 0.0 | [4,10] | `fixed_S=1` | 14, 16, 18, 20 | 4 | 2 | -1.152 ± 1.389 |
| V1 | 0.0 | [4,10] | `fixed_S=1_L>=16` | 16, 18, 20 | 3 | 2 | -1.146 ± 1.391 |
| V1 | 0.0 | [4,10] | `fixed_S=2` | 14, 16, 18, 20 | 4 | 2 | 2.356 ± 0.698 |
| V1 | 0.0 | [4,10] | `fixed_S=2_L>=16` | 16, 18, 20 | 3 | 2 | 2.076 ± 0.475 |
| V1 | 0.0 | [4,10] | `fixed_S=3` | 16, 18, 20 | 3 | 2 | 1.836 ± 0.979 |
| V1 | 0.0 | [4,10] | `fixed_S=3_L>=16` † | 16, 18, 20 | 3 | 2 | 1.836 ± 0.979 |
| V1 | 0.0 | [4,10] | `fixed_y=0.50` | 14, 16, 18, 20 | 4 | 1.5 | 1.666 ± 0.518 |
| V1 | 0.0 | [4,10] | `fixed_y=0.50_L>=16` | 16, 18, 20 | 3 | 1.5 | 1.484 ± 0.389 |
| V1 | 0.0 | [4,10] | `fixed_y=0.67` | 16, 18, 20 | 3 | 1.5 | 1.216 ± 0.750 |
| V1 | 0.0 | [4,10] | `fixed_y=0.67_L>=16` † | 16, 18, 20 | 3 | 1.5 | 1.216 ± 0.750 |
| V1 | 0.0 | [4,10] | `fixed_y=0.70` | 16, 18, 20 | 3 | 1.5 | 1.111 ± 0.809 |
| V1 | 0.0 | [4,10] | `fixed_y=0.70_L>=16` † | 16, 18, 20 | 3 | 1.5 | 1.111 ± 0.809 |
| V1 | 0.0 | [4,10] | `fixed_s=0.167_L>=14` | 16, 18, 20 | 3 | 1 | 0.387 ± 0.666 |
| V1 | 0.1 | [1,3] | `fixed_S=1` | 14, 16, 18, 20 | 4 | 2 | -3.460 ± 10.877 |
| V1 | 0.1 | [1,3] | `fixed_S=1_L>=16` | 16, 18, 20 | 3 | 2 | -8.647 ± 16.723 |
| V1 | 0.1 | [1,3] | `fixed_S=2` | 14, 16, 18, 20 | 4 | 2 | 3.671 ± 1.868 |
| V1 | 0.1 | [1,3] | `fixed_S=2_L>=16` | 16, 18, 20 | 3 | 2 | 3.832 ± 2.195 |
| V1 | 0.1 | [1,3] | `fixed_S=3` | 14, 16, 18, 20 | 4 | 2 | 5.684 ± 0.789 |
| V1 | 0.1 | [1,3] | `fixed_S=3_L>=16` | 16, 18, 20 | 3 | 2 | 4.358 ± 1.553 |
| V1 | 0.1 | [1,3] | `fixed_S=4` | 16, 18, 20 | 3 | 2 | 5.595 ± 1.629 |
| V1 | 0.1 | [1,3] | `fixed_S=4_L>=16` † | 16, 18, 20 | 3 | 2 | 5.595 ± 1.629 |
| V1 | 0.1 | [1,3] | `fixed_y=0.50` | 14, 16, 18, 20 | 4 | 1.5 | 2.843 ± 1.770 |
| V1 | 0.1 | [1,3] | `fixed_y=0.50_L>=16` | 16, 18, 20 | 3 | 1.5 | 2.969 ± 2.079 |
| V1 | 0.1 | [1,3] | `fixed_y=0.67` | 14, 16, 18, 20 | 4 | 1.5 | 3.619 ± 1.020 |
| V1 | 0.1 | [1,3] | `fixed_y=0.67_L>=16` | 16, 18, 20 | 3 | 1.5 | 3.534 ± 1.361 |
| V1 | 0.1 | [1,3] | `fixed_y=0.70` | 14, 16, 18, 20 | 4 | 1.5 | 3.744 ± 0.886 |
| V1 | 0.1 | [1,3] | `fixed_y=0.70_L>=16` | 16, 18, 20 | 3 | 1.5 | 3.199 ± 1.378 |
| V1 | 0.1 | [1,3] | `fixed_s=0.167_L>=14` | 14, 16, 18, 20 | 4 | 1 | 1.902 ± 1.162 |
| V1 | 0.1 | [1,3] | `fixed_s=0.200_L>=14` | 14, 16, 18, 20 | 4 | 1 | 2.921 ± 0.756 |
| V1 | 0.1 | [4,10] | `fixed_S=1` | 16, 18, 20 | 3 | 2 | 2.449 ± 4.958 |
| V1 | 0.1 | [4,10] | `fixed_S=1_L>=16` † | 16, 18, 20 | 3 | 2 | 2.449 ± 4.958 |
| V1 | 0.1 | [4,10] | `fixed_S=2` | 14, 16, 18, 20 | 4 | 2 | 1.083 ± 1.026 |
| V1 | 0.1 | [4,10] | `fixed_S=2_L>=16` | 16, 18, 20 | 3 | 2 | 0.729 ± 2.088 |
| V1 | 0.1 | [4,10] | `fixed_S=3` | 16, 18, 20 | 3 | 2 | 1.644 ± 1.319 |
| V1 | 0.1 | [4,10] | `fixed_S=3_L>=16` † | 16, 18, 20 | 3 | 2 | 1.644 ± 1.319 |
| V1 | 0.1 | [4,10] | `fixed_y=0.50` | 16, 18, 20 | 3 | 1.5 | 0.610 ± 1.839 |
| V1 | 0.1 | [4,10] | `fixed_y=0.50_L>=16` † | 16, 18, 20 | 3 | 1.5 | 0.610 ± 1.839 |
| V1 | 0.1 | [4,10] | `fixed_y=0.67` | 16, 18, 20 | 3 | 1.5 | 0.663 ± 1.702 |
| V1 | 0.1 | [4,10] | `fixed_y=0.67_L>=16` † | 16, 18, 20 | 3 | 1.5 | 0.663 ± 1.702 |
| V1 | 0.1 | [4,10] | `fixed_y=0.70` | 16, 18, 20 | 3 | 1.5 | 0.673 ± 1.411 |
| V1 | 0.1 | [4,10] | `fixed_y=0.70_L>=16` † | 16, 18, 20 | 3 | 1.5 | 0.673 ± 1.411 |
| V1 | 0.1 | [4,10] | `fixed_s=0.167_L>=14` | 16, 18, 20 | 3 | 1 | -0.265 ± 1.425 |
| T4 | 0.0 | [1,3] | `fixed_S=3` | 16, 18, 20 | 3 | 2 | 2.851 ± 1.921 |
| T4 | 0.0 | [1,3] | `fixed_S=3_L>=16` † | 16, 18, 20 | 3 | 2 | 2.851 ± 1.921 |
| T4 | 0.1 | [1,3] | `fixed_S=3` | 16, 18, 20 | 3 | 2 | 5.503 ± 1.619 |
| T4 | 0.1 | [1,3] | `fixed_S=3_L>=16` † | 16, 18, 20 | 3 | 2 | 5.503 ± 1.619 |

<!-- END TABLE C -->

#### Frequency coverage check for $B$ in $[1,3]$

Tables B and C use the original frequency selection. To assess its effect on the rows and fits in question, `review_checks.py` rebuilds the low-frequency $B$ measurements from the cached spectra and correlators at both temperatures. For each $(L,S)$ the three minima below are the smallest of the four pooled level counts at $\Omega=1,2,3$ in that order. The cutoff is ten. The shared center is $\Omega=1$. We repeat the calculation there using the same unit bin width, spin and energy selection, DOS estimator, CG term and momentum averaging. Write the result as $Q_1=L^2 R(1)/S$.

<!-- BEGIN TABLE CENTERS -->

| L | S | Minima, β=0 | Q₁, β=0 | Minima, β=0.1 | Q₁, β=0.1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 16 | 2 | 23, 29, 18 | 43.64 ± 4.94 | 31, 28, 22 | 25.42 ± 4.51 |
| 16 | 3 | 10, 4, 4 | 41.57 ± 8.17 | 16, 9, 8 | 34.56 ± 5.07 |
| 18 | 2 | 133, 110, 92 | 37.05 ± 1.86 | 97, 87, 75 | 28.89 ± 2.73 |
| 18 | 3 | 43, 40, 30 | 43.86 ± 2.30 | 70, 69, 51 | 35.99 ± 2.51 |
| 18 | 4 | 10, 9, 3 | 57.02 ± 2.90 | 18, 13, 15 | 37.49 ± 3.90 |
| 20 | 2 | 461, 433, 400 | 32.88 ± 1.76 | 344, 292, 248 | 29.18 ± 1.23 |
| 20 | 3 | 240, 202, 158 | 37.13 ± 0.75 | 352, 315, 287 | 31.21 ± 1.44 |
| 20 | 4 | 72, 56, 41 | 42.19 ± 0.99 | 119, 102, 84 | 34.80 ± 1.96 |
| 20 | 5 | 13, 9, 7 | 51.67 ± 2.22 | 29, 18, 17 | 37.52 ± 3.13 |

<!-- END TABLE CENTERS -->

For example, at $L=18,S=3,\beta=0$, $Q=32.48$ with the original coverage and $Q_1=43.86$. The one-center rows keep their original values. At $\beta=0$ even the five small-density points now span $32.88$–$43.86$. The narrower range in Table B pertains specifically to those window averages. The next table compares every distinct archived $B$ trajectory for $[1,3]$ with its common-center refit on $L=16,18,20$. The same regression and interpolation rules apply. These fits overlap with the original fits and have only one residual degree of freedom each.

<!-- BEGIN TABLE COMMON -->

| Trajectory | Prediction | [1,3], β=0 | Ω=1, β=0 | [1,3], β=0.1 | Ω=1, β=0.1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fixed_S=2` | 2 | 2.582 ± 0.360 | 3.222 ± 0.499 | 2.810 ± 0.457 | 1.590 ± 0.657 |
| `fixed_S=3` | 2 | 2.812 ± 0.363 | 3.303 ± 0.490 | 3.826 ± 0.497 | 2.830 ± 0.561 |
| `fixed_y=0.50` | 1.5 | 1.993 ± 0.304 | 2.568 ± 0.408 | 2.321 ± 0.392 | 1.198 ± 0.583 |
| `fixed_y=0.67` | 1.5 | 2.222 ± 0.339 | 2.632 ± 0.428 | 3.118 ± 0.431 | 2.014 ± 0.582 |
| `fixed_y=0.70` | 1.5 | 2.068 ± 0.331 | 2.558 ± 0.432 | 3.060 ± 0.458 | 2.063 ± 0.527 |
| `fixed_s=0.167_L>=14` | 1 | 1.322 ± 0.314 | 1.809 ± 0.414 | 2.281 ± 0.439 | 1.301 ± 0.533 |

<!-- END TABLE COMMON -->

For $\beta=0.1$ restricting the measurement to $\Omega=1$ lowers the exponents at $S=3,y=0.67,s=0.167$ to $2.83\pm0.56$, $2.01\pm0.58$ and $1.30\pm0.53$, respectively. At $\beta=0$ the shifts for the same trajectories go in the opposite direction. Using a common frequency changes both the observable and its statistical weights. This sensitivity limits the interpretation of the differences from $2,1.5,1$ in Table C. The common-center fits cannot settle the asymptotic powers either.

#### Check from off-diagonal histograms

At $\beta=0$, for the $B$ channel $S\to S+2$ centered at $\bar S=2$, the code also takes centered spin differences of the log of an estimated spectral weight (`direct_gamma_S`). It pools squared matrix elements, removes the CG factor and uses densities evaluated at sector means. With frequency bins of width $0.25$, the labels $2,6$ refer to windows $[1,3]$, $[4,8]$ and their negatives. The half-difference of positive and negative derivatives in the higher window is $-0.1943,-0.1765,-0.1546$ at $L=16,18,20$. The half-sum in the lower window is $-0.0985,-0.0734,-0.0495$. This derivative follows changing sector mean energies. It differs from the log ratios at common initial energy in Eq. (12), so these numbers do not give independent confirmation of any KMS exponent.

---

## Part III. Scope and reproduction

The exact projection identities apply to sector traces. A regular saddle and smooth response are needed to extract the spin powers, and interpreting sector averages as the smooth functions in eigenstate thermalization needs additional assumptions. The cases treated here do not settle ordered phases, nonregular windows or atypical eigenstates. The infinite-temperature integrated weight and first frequency moment constrain the spectrum but do not fix its shape at specified frequencies.

The KMS analysis has at most four sizes and often just one degree of freedom after fitting two parameters. The nominal windows can sample different centers across sizes and spin sectors. The scale of the entropy subtraction is itself sensitive to density estimation. At fixed nonzero spin density small final sectors are an additional limitation. The dynamical powers in all three regimes, the limiting element distributions, and higher-order matrix-element correlations remain open.

A new diagonalization through $L=20$ (`ed_rerun_summary.json`) reproduces the archived spin-changing residuals to within $1.1\times10^{-11}$ and the fitted exponents to within $6.7\times10^{-10}$ in absolute value. This checks numerical reproducibility. It does not bound the finite-size or estimator errors.

The data are in `analytic_results.json`, `ed_fss_summary.json` and `review_checks.json`. From this directory, `python3 review_tables.py` checks the row identities, refits the trajectories and compares the Part II tables with the data. It needs only the Python standard library. The [README](README.md) gives the one-thread commands to rerun `su2_eth_analytic.py` and `su2_eth_ed.py` and to regenerate the tables. The [issue text](issue.md) states the revised claim.
