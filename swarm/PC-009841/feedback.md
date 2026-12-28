# Information left after revealing the leading direction

**Proved analytically.** In the regime $\alpha(3+\rho)<2$ the subspace of the clicked rows and its first Takagi vector leave a further signal in the remaining frame. This file gives an explicit statistic. As in [spectrum.md](spectrum.md) the comparison is for a fixed proposed mask with Haar posterior weighting. The obstruction to normalized scores in [normalized.md](normalized.md) uses different information.

Use $n,h,S$ and the notation of spectrum.md. Let $D=(RR^t)_{SS}$ and write a Takagi factorization
\[
 D=V\operatorname{diag}(d_1,\ldots,d_h)V^t,\qquad d_j=\sqrt{\lambda_j}.
\]
For the top direction $y=Ve_1$ use its Takagi phase, so only the sign is arbitrary. Define $a_i=h|y_i|^2 y_i$, $D'=D-d_1 yy^t$. Under true exact support, in probability,
\[
        a^\dagger D'\bar a\ \longrightarrow\
        4(1-p)^2 q^3 \sqrt{b_+}\,\frac{x_-(b_+)}{\rho+p}>0,\qquad
        q=\frac{\rho-x_-(b_+)}{\rho+p}. \tag{1}
\]
The statistic is sign independent. Under a model keeping the same spectrum and top vector but filling out the frame by an independent uniform completion, it tends to zero. Indeed on that completion the conditional second moment is $O(\|a\|^4/h)$ by the sphere fourth moment, and $\|a\|$ is tight by Section 5 of spectrum.md. There is also separation from **any** model using a uniform completion if one tests the tight norm bound and top gap together with (1).

## 1. A coherent-state calculation

Fix a typical subspace and its singular values for the moment. The normalized projected pair state $\tau$ in the diagonal Takagi basis has total $n$ and generating matrix $\operatorname{diag}(d_j)$. The remaining Haar frame $V$ has density
\[
        D_n(h)\operatorname{tr}(M V^{\otimes n}\tau(V^\dagger)^{\otimes n})
\]
with $M$ the uniform positive-composition state. First replace $M$ by a coherent power $|z^{\otimes n}\rangle\langle z^{\otimes n}|$, $\|z\|=1$. Then $u=V^\dagger z$ has density $D_n(h)\langle u^{\otimes n},\tau u^{\otimes n}\rangle$ on the unit sphere. Given $u$, $V$ is uniform subject to $Vu=z$. Put
\[
                 A=u_1,\qquad H=\sum_{i\ge2} d_i\bar u_i^2 .
\]
In this law
\[
       |A|^2\to q,\qquad
       A^2 H\to \sqrt{b_+}\,q\, x_-(b_+)/(\rho+p) . \tag{2}
\]
These limits in moments use only the spectral and number concentration of Section 4 of spectrum.md. They apply on every sequence of spectra with its top limit, positive gap and bulk trace limit there.

For a proof, sphere moments of $d$ entries and $d$ conjugates of $u$ are the expectations in $\tau$ of the corresponding product of annihilations followed by creations, divided by $(n+h)_d$. This is the antinormal moment formula. It follows by expanding the sphere resolution in occupations, or by integrating the normalized complex Gaussian and separating its radius. Thus $|A|^2$ concentrates at the limit of the top occupation divided by $n+h$. For the second assertion use the operator
\[
          T=\sum_{i\ge2}d_i(a_i^\dagger)^2 a_1^2
\]
where in this display $a_i$ denotes the annihilator. On the pure vector $\psi$ of $\tau$, in the occupation basis, we have the exact identity
\[
            (T\psi)(\nu)=d_1(\nu_1+1)(n-\nu_1)\psi(\nu).
\]
Indeed moving a pair from coordinate 1 to $i$ into the final occupation $\nu$ gives $d_1(\nu_1+1)\nu_i$ times the final coefficient by the single-mode squeezed coefficients. This also holds at zero singular values by continuity or direct multiplication. The first moment of $A^2 H$ is $\langle T\rangle/(n+h)_2$ and its squared absolute moment is $\langle T^\dagger T\rangle/(n+h)_4+O(1/m)$. To check the error, write $Q=\sum_{i\ge2}d_i a_i^2$. The antinormal product is $a_1^2(a_1^\dagger)^2 Q Q^\dagger$ whereas $T^\dagger T=(a_1^\dagger)^2 a_1^2 Q Q^\dagger$. Their difference uses $4N_1+2$ on mode 1. On the sector $\|Q Q^\dagger\|=O(m^2)$: entrywise in the occupation basis dominate by the same nonnegative matrix at all $d_i=1$, whose norm bound follows from the harmonic decomposition in Section 3 of [sources.md](sources.md), or $[Q,Q^\dagger]=4N_{\rm bulk}+2(h-1)$ in that case. Thus the error after division is $O(1/m)$. The exact identity for $T\psi$ and top occupation concentration prove the second limit of (2). Boundedness gives moment convergence.

## 2. Conditioning the frame and restoring the actual measurement

Under the coherent calculation, $y=V e_1$ satisfies $y^\dagger z=A$ and has the representation
\[
             y=\bar A z+\sqrt{1-|A|^2}\,\xi ,
\]
where $\xi$ is uniform orthogonal to $z$. Given also $y$, the remaining map is uniform between the complements of the two known directions. For fixed $z,u,y$ put $B_a=a^\dagger(z-Ay)$, now returning to the vector $a$ of (1). When $|A|<1$,
\[
 a^\dagger D'\bar a
     =\frac{B_a^2 H}{(1-|A|^2)^2}+\text{error}.
 \tag{3}
\]
The first term is the conditional mean and the conditional second absolute moment of the error is $O(\|a\|^4/h)$. Indeed the coordinates of $V^\dagger a$ in the input complement are a uniform vector there of a fixed length bounded by $\|a\|$. Its component along $(u-Ae_1)/\sqrt{1-|A|^2}$ is known. Expanding the quadratic form on the bulk, terms involving the random complement have zero mean and the bound follows by its second and fourth sphere moments, using operator norm at most one and squared Hilbert–Schmidt norm at most $h$. Although (3) is useful for typical $u$, we detail below how to handle the symbol substitution at all $u$.

As in Section 5 of spectrum.md, to restore $M$ first integrate the frame at fixed $u$ and then apply the linear substitution on the $z$ variables. It maps unbalanced site powers to zero and
\[
          \prod_i|\sqrt h\, z_i|^{2r_i}\ \mapsto\
          h^{\sum r_i}\mathbb E_M\prod_i X_i^{\underline{r_i}}/
                                                    n^{\underline{\sum r_i}},
\]
for occupation numbers $X_i$. For a fixed number of sites and fixed exponents the limit is the product of $r_i!p^{r_i-1}$ over nonzero exponents. This is an identity of linear functionals on bounded-degree sphere polynomials balanced overall, even when pieces of the calculation are integrated in stages. The functional respects $\sum_i|z_i|^2=1$ by the falling-factorial identity and is the desired expectation on the final symbol by uniqueness.

We record why this substitution is legitimate for the sums and for possibly exceptional $u$ in (3). For every fixed $u$ one can average all entries of $V$ jointly by writing $V=z u^\dagger+V_\perp$, where $V_\perp$ is the Haar complement isometry. The resulting polynomial in $z,\bar z$ has degree bounded by the degree of the statistic in $V,\bar V$, independently of dimension. On any event for $u$ the first and second absolute moments of the statistic have polynomial symbols bounded on the coherent sphere by $h^{O(1)}$ since $\|a\|\le h$. For uniform control near $|A|=1$ we use the following more specific expansion.

Write $e_1=\bar A u+g$ with $g\perp u$, $\|g\|^2=1-|A|^2$. Choose an input unit vector along $g$, so its image is $\xi$. Every other column can be expanded along $z,\xi$ and their common random complement with coefficients of magnitude at most one. In particular the restriction of the quadratic form after fixing $z,\xi$ to the two known directions has operator norm at most one, with cross map to the unknown block of norm at most one. The conditional mean in (3) is a quadratic expression in $a^\dagger z,a^\dagger\xi$ with bounded coefficients in this basis, **including when $|A|\to1$**. More explicitly the normalized output direction $(z-Ay)/\sqrt{1-|A|^2}$ equals $\sqrt{1-|A|^2}\,z-A\xi$ and the associated input quadratic coefficient $H/(1-|A|^2)$ has modulus at most one. The conditional error variance is a sum of a linear-complement contribution and a quadratic-complement contribution. By the complex sphere moments the former is a bounded quadratic form in $a^\dagger z,a^\dagger\xi$ times $\|a_\perp\|^2/(h-2)$ with bounded coefficients, and the latter a multiple of $\|a_\perp\|^4$ bounded in coefficient by $2h/((h-2)(h-1))$. Here $\|a_\perp\|^2=\|a\|^2-|a^\dagger z|^2-|a^\dagger\xi|^2$.

Each of $\|a\|^2,a^\dagger z,a^\dagger\xi$ is an empirical average of fixed-degree site polynomials in $\sqrt h\,z_i,\sqrt h\,\xi_i$ with coefficients uniformly bounded for all $A$. For any fixed product, integrate $\xi$ by the sphere pairing rule on $z^\perp$ and apply the displayed substitution. The resulting moments are bounded uniformly, and products converge to the products of the one-site moments using independent circular normal noise for $\sqrt h\,\xi_i$ and the substituted moments for $\sqrt h\, z_i$. In detail, expanding the averages gives only a vanishing fraction of terms with repeated sites, each bounded by fixed-order moments. On distinct sites the pairing factors $\delta_{ij}-z_i\bar z_j$ reduce to $\delta_{ij}$ up to terms of order $1/h$ in coefficients of scaled variables, and $h^d/(h-1)_d\to1$ for $d$ pairs. The substitution then factors in the limit. All estimates are uniform in the bounded scalar coefficients. This shows that the integrated error variance after substitution is $o(1)$, and the mean and squared absolute mean expressions have bounded substituted moments even outside any chosen compact interval for $|A|^2$. The exceptional mass there can be discarded using (2).

For $t=|A|^2$ near $q$ the limiting single-site calculation gives
\[
  a^\dagger z\ \leadsto\ 2 A(1-t+pt),\qquad
  a^\dagger y\ \leadsto\ 2(1-(1-p)t^2)
\]
in the just-described sense of factored moments. These are obtained by expanding $y=\bar A z+\sqrt{1-t}\,\xi$ with the substituted second and fourth moments $1,2p$. Hence $B_a$ gives $-2A(1-p)t(1-t)$, and the first term in (3) gives $4(1-p)^2 t^2 A^2 H$. Apply (2) to this and its squared absolute value. Both converge to the moments of the constant in (1), so the actual statistic concentrates by the second moment method. The conditional argument holds on every typical spectral sequence, proving the joint assertion by spectrum.md.

