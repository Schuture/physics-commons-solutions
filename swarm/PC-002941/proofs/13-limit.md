# 13. Taking the Maxwell low-frequency limit on the random source

**Proved.** We finish (11.2). The corrected polarization which drives the transfer of energy into other modes is random and correlated with the inverse in (11.5). The first part of the proof justifies replacing that inverse by the effective constant-coefficient one in the scaled quadratic form.

## 13.1 Resolved low-frequency vectors

Let $H$ be as in Section 11. For a unit direction $u$ define the effective mass on $u^\perp$ by
$$
              W(u)=H-\frac{H u u^T H}{u^T H u}.
$$
On $u^\perp$ it has the bounds of (11.4) by minimization over the longitudinal component along $u$. Let $\bar W_p$ on $T_p$ be the multiplier $W((D+p)/|D+p|)$, and $\bar R_p(z)=(K_p-z\bar W_p)^{-1}$. Frequencies with $D+p=0$ have zero spectral projection on $Q$ for $|p|<1$ by Section 8.2. Take $p=\kappa n$, $z=\kappa^2\zeta$, $\zeta=x+iy$ with $x$ in a compact subinterval of $(0,\infty)$ and $0<|y|\le1$. Define
$$
        U_\kappa(\zeta)=\kappa^{2-d/2}\bar R_p(z)Y_p .
 \tag{13.1}
$$
We have
$$
 \|U_\kappa(\zeta)\|\le C/|y|,\qquad
 \lim_{M\to\infty}\limsup_{\kappa\downarrow0}
     \|\mathbf1_{|D|>M\kappa} U_\kappa(\zeta)\|=0
       \quad\text{for fixed }\zeta.
 \tag{13.2}
$$
In fact the inverse symbol is bounded by $C|y|^{-1}(\kappa^2+|q|^2)^{-1}$ by ellipticity and $|p|=\kappa$. The high part $|q|\ge 1/2$ costs $O(\kappa^{2-d/2})$ for small $\kappa$. Near zero the spectral density of $Y_p$ is bounded by Section 12, so after $q=\kappa b$ use integrability of $(1+|b|^2)^{-2}$ for $d=2,3$.

We also need an approximation property. At fixed $\zeta$, for every tolerance, $U_\kappa$ can be approximated to that tolerance in $L^2(\Omega)$ for all sufficiently small $\kappa$ by $T_p$ vectors $V_\kappa$ with frequencies in $|D|\le M\kappa$ and **uniformly bounded moments of any fixed finite order**. Here $M$ and the bounds may depend on the approximation. To verify it, in representation (12.1) rescale the Fourier data by $\kappa^{d/2}$ and put $q=\kappa b$. By (12.8), (13.1) and (13.2) the data converge in $L^2(db\times d\mathbb P_\xi)$ to
$$
 [\,|n+b|^2-\zeta W(u)\,]_{u^\perp}^{-1}
               T(u) D(u) M_v e,\qquad u=(n+b)/|n+b| .
 \tag{13.3}
$$
There is no limiting periodic part. Cut to a compact set of $b$ avoiding $-n$ with a smooth cutoff. Approximate the label factors $M_v e$ in $L^2$ by bounded functions of finitely many labels in the same difference space, by applying $\mathcal D_{0,v}$ to finite-coordinate approximations. This gives finite sums of smooth compactly supported vector factors in $b$ times such label variables. The vector factors are transverse by (13.3). Undo the scaling and transform. Each resulting summand in the stationary field is of the form
$$
          \sum_{j\in\mathbb Z^d} \kappa^{d/2}
                        g(\kappa(x-j))\, h(S_j\xi)
$$
on the reference cell, with $g$ Schwartz and $h$ bounded centered depending on finitely many labels. The weights have uniformly bounded sum of squares for $0<\kappa<1$. Partition the lattice into finitely many residue classes to have independent $h$ within each class. In an even moment expansion there is no contribution from indices appearing just once. Grouping the remaining terms by multiplicity bounds the moment by a constant times the corresponding power of the sum of squares (use $\ell^s\le\ell^2$ in norm for $s\ge2$). This proves the approximation, with general finite moments by Hölder.

## 13.2 Low-frequency action of the static operator

For fixed $\zeta$ and every fixed $M'$ we claim
$$
 \|\mathbf1_{|D|\le M'\kappa}(W_p-\bar W_p) U_\kappa(\zeta)\|
                      \longrightarrow0.
 \tag{13.4}
$$
By the uniform bounds it suffices to prove this for $V_\kappa$ above.

We first record an elementary product rule for separated frequencies. Suppose $f_0$ is a stationary mean-zero scalar or matrix in some $L^s(\Omega)$ with $s>2$, and $b_\kappa$ has support $|D|\le M\kappa$ with uniformly bounded moments of all finite orders. Then in $L^2$
$$
  \mathbf1_{|D|\le M'\kappa}(f_0 b_\kappa)\to0,\qquad
  L_p(f_0 b_\kappa)-(L_0 f_0)b_\kappa\to0 ,
 \tag{13.5}
$$
where the projection in the second assertion acts columnwise on the matrix and $b_\kappa$ supplies scalar weights to its columns. Here is a proof. Approximate $f_0$ in $L^{s_1}$, $2<s_1<s$, by bounded stationary functions supported in a fixed compact frequency annulus away from zero. To do so truncate magnitudes, subtract the mean and smooth with frequency cutoffs at large radius, also removing a neighborhood of zero. For bounded input the convergence in $L^2$ follows by the translation representation, and in $L^{s_1}$ by uniform boundedness from the cutoff kernels in $L^1$. Errors in (13.5) are small by Hölder and the stationary projection bounds of Section 11.3. For an annular input the product support misses the shrinking ball, by addition of Fourier supports on physical lifts. On the supports of $f_0$ and the product use the multiplier $\Pi(q+p)$ with a common smooth annular cutoff which is one there. Its kernels are uniformly Schwartz and converge to the unshifted one. In the convolution move $b_\kappa$ to the observation point at cost tending to zero since $\|T_h b_\kappa-b_\kappa\|_2\le M\kappa |h|\|b_\kappa\|_2$. This proves (13.5). The support calculation uses bounded annular approximants and smooth band-limited lifts as justified in Section 8.2.

Set $b_\kappa=(\mathbf1+L_p C_0)^{-1}V_\kappa$ on $Q$. This multiplier is bounded by (11.4) and preserves the low support. It also preserves the required moment bounds for the chosen approximants since on their scaled compact supports away from $-n$ it is a smooth matrix of $b$ independent of $\kappa$. Apply the Schwartz-kernel representation after (13.3). We have $F_0=\mathbf1-L_0 Z_0$ and $Z_0=C_0+(Z_0-C_0)$, with the centered part in some stationary $L^s$, $s>2$, by (11.6). Thus
$$
 \begin{split}
 (\mathbf1+\lambda L_p I) F_0 b_\kappa
  &= b_\kappa-(L_0 Z_0)b_\kappa+L_p(Z_0 b_\kappa)\\
  &= b_\kappa+L_p C_0 b_\kappa+o(1)=V_\kappa+o(1)
 \end{split}
$$
in $L^2$ by (13.5). Inverting gives $F_p(V_\kappa)=F_0 b_\kappa+o(1)$. Hence
$$
        W_p V_\kappa=V_\kappa+T_p Z_0 b_\kappa+o(1).
$$
The centered part in this last expression vanishes under the indicated low projection by (13.5). The remaining expression $V_\kappa+T_p C_0 b_\kappa$ is exactly $\bar W_p V_\kappa$ by longitudinal elimination along each direction $u$. This proves (13.4), including the dependence between the field and medium.

## 13.3 Comparing resolvents

If $g_\kappa$ is bounded in stationary $L^2$ on $T_p$ with vanishing low projections as in (13.4), then $\kappa^2 \bar R_p(z)g_\kappa\to0$ in norm for fixed $\zeta$ by splitting at $|D|\le M'\kappa$ and then taking $M'\to\infty$. Also $\kappa^2 R_p(z) g_\kappa\to0$ by the identity
$R_p=\bar R_p+z R_p(W_p-\bar W_p)\bar R_p$
and $\|\kappa^2 R_p\|\le C/|y|$.

Put $\Delta_p=W_p-\bar W_p$. The twice iterated inverse identity gives
$$
 \begin{split}
 \kappa^{2-d}\langle Y_p,(R_p-\bar R_p)Y_p\rangle
  &=\zeta\langle U_\kappa(\bar\zeta),\Delta_p U_\kappa(\zeta)\rangle\\
  &\quad+\zeta^2 \langle U_\kappa(\bar\zeta),
            \Delta_p \kappa^2 R_p\Delta_p U_\kappa(\zeta)\rangle
                 \longrightarrow 0 .
 \end{split}
 \tag{13.6}
$$
The first term tends to zero by (13.2) and (13.4), the second by the preceding paragraph. The right side is bounded by $C|y|^{-3}$ by (13.2). Thus the comparison survives testing the outgoing boundary via (10.6) by dominated convergence, also with the $\zeta^2$ factor from (11.5). This proves that the exact loss in (11.2) has the same tested limit as the diagonal effective resolvent.

## 13.4 Surface integral and positivity

The boundary for $\bar R_p$ can be evaluated directly by its Fourier representation. Write $b_j(u)>0$, $v_j(u)$ for eigenvalues and orthonormal eigenvectors of $W(u)$ on $u^\perp$ with $1\le j\le d-1$. Only sums over equal eigenvalues matter. With $dS$ ordinary sphere area, the answer is
$$
 \boxed{\displaystyle
 B_e=\frac{\pi}{2(2\pi)^d}\int_{\mathbb S^{d-1}}
   \sum_{j=1}^{d-1} b_j(u)^{(d-2)/2}
     v_j(u)^*D(u)\Sigma_e D(u)^* v_j(u)\ dS(u).}
 \tag{13.7}
$$
Indeed the imaginary part of each inverse gives
$\pi\delta_{\rm D}(|q+p|^2-\kappa^2 x b_j(u))$ with $u=(q+p)/|q+p|$. This calculation is meant integrated in $x$ first, by the spectral measure argument after (11.5). Only frequencies $q=O(\kappa)$ occur since the test has compact positive support, so no reciprocal peak contributes. In the continuous integral put $q+p=\kappa t u$ and use (12.6)–(12.8), with uniform convergence of the covariance factors as $\kappa\to0$ on the resulting compact radial range. Indeed only $D_{p+q}$ depends discontinuously on direction at zero and it is uniformly approximated there by $D(u)$ by $C_s\to C_0$. The scaling gives $\kappa^d$ in volume, $\kappa^{-2}$ from the delta and $\kappa^4 x^2$ from $z^2$. The radial integral of $t^{d-1}\delta_{\rm D}(t^2-x b_j)$ gives $(x b_j)^{(d-2)/2}/2$, proving (11.2) and (13.7).

Finally $\Sigma_e$ is nonzero positive semidefinite by Section 12.3. For any nonzero vector $v$ in its range, $T(u)D(u)v$ can vanish only when $v$ is a complex multiple of $H u$. This condition excludes all but at most two directions by invertibility of $H$. Thus (13.7) is strictly positive. As in Section 10 the bin assertion follows by positivity and smooth approximation.

**Numerical.** [The Maxwell checks](../data/check_maxwell.txt) include a projection commutator on modulated plane waves and the transverse ellipticity and angular positivity in examples with anisotropic $H$. Equations (13.2)–(13.6) are limits proved analytically.
