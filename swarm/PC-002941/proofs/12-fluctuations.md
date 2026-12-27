# 12. Static flux fluctuations for bulk Maxwell fields

**Proved.** Work with (11.3) and with $a$ small enough for (11.6). A deterministic constant input has no direct low-frequency fluctuation from a single factor of $I$. We now prove that the **corrected** polarization $Z_p$ has a nonzero long-wavelength fluctuation, including the entire static interaction at the chosen contrast.

## 12.1 A translation representation using single-label differences

Order the labels $(j,v)$ lexicographically, with the fixed order of families inside a cube. Write $\mathcal D_{j,v}$ for conditional expectation given the labels through $(j,v)$ minus conditional expectation given the strictly preceding labels. For functions of the labels these are orthogonal projections with mutually orthogonal ranges. Their sum is the projection off the label mean, by checking first on functions of finitely many labels. The order is invariant by integer shifts.

For any stationary $u$ write $u(\xi,y)$ in anchored coordinates without the plane phase as after (11.3), and set
$$
             u_v(\xi,y)=\mathcal D_{0,v} u(\xi,y).
$$
The notation $u_{\rm per}(x)=\mathbb E_\xi u(\xi,x)$ means the periodic mean. We have
$$
 \|u-u_{\rm per}\|^2=\sum_v \mathbb E_\xi\int_{\mathbb R^d}|u_v(\xi,y)|^2dy .
 \tag{12.1}
$$
Indeed expand on the unit cell in all differences. The $(j,v)$ difference has the law of the $(0,v)$ difference on the cell displaced by $-j$. Conversely any family on the right in the respective difference spaces gives the stationary random part by the orthogonal sum of its shifted copies $u_v(S_j\xi,y-j)$. Translation by $h$ acts in this representation by $y\mapsto y+h$. This follows first for anchored translations by the definition of the suspension, with the cell index included in $y$. Thus in the Fourier transform of $u_v$ in $y$ (convention $e^{-iq\cdot y}$) a multiplier in $D$ acts at $q$. The norm uses $dq/(2\pi)^d$. The periodic mean has the discrete frequencies of Section 8.2.

We will calculate the transforms in (12.1) for $Z_p$. Use $\xi'$ obtained from $\xi$ by independently replacing the label $(0,v)$, with all other labels fixed. A prime on a field evaluates it in $\xi'$. Conditional expectation of the original minus the primed variable given the original labels through $(0,v)$ equals $\mathcal D_{0,v}$ of that variable. The replacement changes $I$ on a set of volume at most $d_j$ in $Q_j$, with $d_j$ a deterministic rapidly decreasing sequence (depending on $a$) by Section 1. For this and subsequent changes on one label use
$$
 \left\|\int_{Q_j}|I-I'|\,|F_p|\,|F'_s|\,dy\right\|_{L^2(\xi,\xi')}
        \le C d_j^{1-2/r'} .
 \tag{12.2}
$$
This follows from Hölder in space and probability and (11.6). It holds also when the pair of labels have dependent joint law but bounded marginal densities relative to the original law. For $|p|,|s|<1$ the right side is summable. All such estimates below concern the joint law, allowing null sets as needed.

## 12.2 The local perturbation and its dual plane wave

Lift with the plane phase $e^{ip\cdot y}$ in this paragraph. The differences
$$
 \delta F=e^{ip\cdot y}(F_p-F'_p),\qquad
 \delta Z=e^{ip\cdot y}(Z_p-Z'_p)
$$
are in $L^2$ on space times paired samples. For the ordinary physical longitudinal projection $\Pi$,
$$
 \delta F=-\Pi\,\delta Z,\qquad
 (\mathbf1+\lambda I'\Pi)\delta Z=
               e^{ip\cdot y}\lambda(I-I') F_p .
 \tag{12.3}
$$
A useful verification, especially since the unperturbed lifts have infinite spatial norm, is to iterate
$$
 F^{(0)}=\mathbf1,\qquad F^{(l+1)}=\mathbf1-c L_p(2I-1)F^{(l)}
$$
on constant inputs with $c$ from (11.7). The fixed point is (11.3) because $L_pF_p=F_p-\mathbf1$. The iterates converge in stationary $L^r$ by (11.7), so $e^{ip\cdot y}(I-I')F^{(l)}$ converges in global joint $L^2$ by the cell-volume argument of (12.2). On any input whose paired lift difference lies in this space, $L_p$ on both samples produces as difference exactly the physical $\Pi$ on that difference. The constant removed by $Q$ cancels. For the remaining statement use the smooth annular cutoffs of Section 11.3 to get the identity by convolution, then take strong $L^2$ limits locally on the lifts and globally on their difference. Thus the lifted differences iterate with linear part $-c\Pi(2I'-1)$ of norm less than one and a convergent inhomogeneous term. They converge in global joint $L^2$ to the differences of the stationary solutions. The same is then true for $Z_p$, and (12.3) follows directly. This proof applies also to the paired changes with bounded marginal densities used below.

For $|s|<1$ set
$$
 D_s=(\mathbf1+C_s\Pi(s))^{-1}.
$$
Here this symbol denotes a finite matrix, whereas $D$ alone is the translation generator. The inverse is uniformly bounded by (11.4) and the rank-one formula. The adjoint inverse of $\mathbf1+\lambda I'\Pi$ applied to a plane wave $e^{is\cdot y} b$ is, in the superposition sense specified next,
$$
                 e^{is\cdot y} F'_s D_s^* b .
 \tag{12.4}
$$
Indeed $\Pi(D+s)$ differs from $L_s$ by $\Pi(s)P_0$. Using $C_s=P_0\lambda I F_s$ and $C_s^*=C_s$, applying $\mathbf1+\lambda\Pi(D+s)I$ to $F_s$ gives $\mathbf1+\Pi(s) C_s$. For smooth deterministic Fourier amplitudes $b(s)$ compactly supported in $|s|<1$, integrate (12.4) against $ds/(2\pi)^d$. This packet is in global joint $L^2$ by (8.5), with no time dependence needed. The physical $\Pi$ acts on the packet by the stationary $\Pi(D+s)$ before integration. This follows by convolution and then the same cutoff limits using (8.5). Multiplication by $I'$ also passes through the packet. Thus the integrated formula is the actual adjoint inverse by uniqueness (use the compression argument of (11.3) on physical space). This justifies duality without a decay hypothesis on an individual plane wave.

Write $\mathbb E_v$ for conditioning on the original labels through $(0,v)$, integrating out the resampling as well. For $|p|,|p+q|<1$ define
$$
 M_v(q,p)=
   \mathbb E_v\int_{\mathbb R^d} e^{-iq\cdot y}
               F'_{p+q}(\xi',y)^*\,\lambda(I-I')(y)\, F_p(\xi,y)\,dy ,
 \qquad M_v=M_v(0,0) .
 \tag{12.5}
$$
Here and below a prime already indicates evaluation in $\xi'$. By (12.2) and (11.6) these are continuous in $(q,p)$ in label $L^2$ and uniformly bounded there. In (12.1) the transform of the $v$ difference for $Z_p$ is
$$
               \widehat{(Z_p)_v}(q)=D_{p+q} M_v(q,p) .
 \tag{12.6}
$$
Indeed test (12.3) against a deterministic packet with Fourier variable $s=p+q$ and use (12.4). The conditionally expected transform of the left input $\delta Z$ is the desired transform, since the phase of the lift shifts frequency by $p$. Conditioning commutes with the deterministic Fourier test, and (12.2) justifies integrating the right side first in space or in $q$. This proves (12.6) in local $L^2$ by testing, without requiring an $L^1$ tail of $\delta Z$ itself. In particular $M_v$ belongs to the $(0,v)$ difference space by (12.6), continuity and invertibility away from $p+q=0$.

For a unit vector $u$ put $T(u)=\mathbf1-uu^T$ and
$$
 D(u)=(\mathbf1+C_0 uu^T)^{-1},\qquad
 \Sigma_e=\sum_v\mathbb E_\xi[(M_v e)(M_v e)^*] .
 \tag{12.7}
$$
Near zero the random part of $Y_p$ thus has bounded spectral density. With $p=\kappa n$, $q=\kappa b$ for fixed $b$ with $n+b\ne0$, its Fourier data in (12.1) converge in label $L^2$ to
$$
                   T(u)D(u) M_v e,\qquad u=(n+b)/|n+b| .
 \tag{12.8}
$$
There is no low periodic part, since $Y_p$ has mean zero.

## 12.3 Strict positivity of the static fluctuation

We show $\Sigma_e\ne0$ for every unit $e$, for all sufficiently small fixed $a$. In fact consider just one family $v$, say $e_1$, with all other labels held common. For the unmodulated fields $F=F_0$, write
$$
        d(i,j)=\int F_i^*(w_i-w_j)F_j
$$
when the selected label has values $i$ and $j$ in the two configurations. These letters are label values here. The integral is a matrix and is absolutely integrable by (12.2). In physical space $F_i$ has gradient columns and $w_i F_i$ has divergence-free columns by (11.3) at $p=0$. The *differences* of these fields between configurations are globally in $L^2$ by (12.3). We have
$$
                       d(i,j)+d(j,l)=d(i,l).
 \tag{12.9}
$$
Indeed on expanding the difference the surviving terms are the pairings of $w_iF_i-w_jF_j$ with $F_j-F_l$ and of $F_j-F_i$ with $w_jF_j-w_lF_l$. Both vanish by orthogonality of divergence-free and gradient fields on the whole space (ordinary Fourier projection). All expansions can be made in the integrable products of differences. This proof works for triples with bounded marginal densities, including coupled ones.

Suppose $\Sigma_e=0$. Then $M_v e=0$ a.s. and in particular
$\mathbb E[d(i,j)e\mid i]=0$ for independent original and replacement labels with common remaining labels. By (12.9) taking $j$ independent and comparing $i$ and $i+\delta$ instead, we obtain
$$
            \mathbb E[\mathbf1_{i\le 2a-\delta}\,d(i+\delta,i)e]=0 .
 \tag{12.10}
$$
Here changing the value of this one label changes its pair separation and a rapidly decreasing set of common center shifts. The assertion follows because each term with $j$ independently resampled has conditional mean zero for a.e. value of its first argument.

We differentiate (12.10) by the coordinate change of Section 8.3. We detail the static justification. Denote by $w',F'$ the changed sample and let $\varphi$ translate each old ball onto the corresponding changed one, with derivative $J$. Write
$$
 \tilde F=J^T F'\circ\varphi,\qquad
 \tilde w=w\det J\,J^{-1}J^{-T}.
$$
The field $\tilde F$ is a gradient, $\tilde w\tilde F$ is divergence free, by change of variables on test functions. The identity needed is
$$
             \int F'^*(w'-w)F
                      =\int\tilde F^*(\tilde w-w)F .
 \tag{12.11}
$$
For rigor with infinitely many moving balls, first change variables only on finitely many collars. The two fields before and after that pullback differ on a bounded set only. Formula (12.9) applies to the three fields and symmetric positive matrix weights. The increment between the pullback and the changed field itself vanishes. Indeed pair the compactly supported divergence-free flux difference with a gradient column of $F'$, and the compactly supported gradient difference with a divergence-free flux column of $w' F'$. The latter gradient is that of the changed potential composed with $\varphi$ minus itself, supported locally, so these are valid weak tests by cutoff and smooth approximation. For the first pairing the potential of $F'$ can also be cut off outside a neighborhood of the support. For the limit use (12.2) on the unpulled tails. On pulled collars the new weight differs from the original $w$ by $O(\delta)$ times a rapid bound in distance from the selected cell. Norms of fields in cell mean square are uniformly bounded under pullback by the Jacobian bound. This proves (12.11) in $L^1$ of the paired samples.

Divide by $\delta$ and take the limit in expectation as in Section 8.4. The pullbacks converge locally in joint $L^2$ by translation continuity of the label data, smooth spatial approximation and the uniform Jacobian bound. The metric derivative is $(\operatorname{div} X)\mathbf1-\nabla X-\nabla X^T$ where the cutoff velocity $X$ varies in the host only. Thus the limiting matrix, on testing its quadratic form on a constant vector $b$, is the expectation of
$$
               \int \mathcal D(F b):\nabla X .
 \tag{12.12}
$$
There is no extra boundary term from the shrinking label strip, by integrability and the preceding limits.

This matrix is invertible for small $a$. Indeed (9.10) holds here with zero curls and no magnetic field, by precisely its divergence calculation. In (9.7) the transverse field for input $b$ is simply $b$. Estimates (9.8), (9.11) and (9.12) hold with $U=U_0=b$, by the same compression and separated-kernel bounds. The self terms, remote estimates and the exact cancellation of common translations from the partner terms are then those of (9.13). Consequently the limiting matrix in (12.12) is
$$
 -\frac{4d\lambda^2 c_\lambda^2 f^2 |v|}{s_d}\,
        \mathbb E (2A_{v,0}|v|)^{-d-1}
        (d\hat v\hat v^T-\mathbf1)+o(f^2 a^{-d-1}),
 \qquad c_\lambda=(1+\lambda/d)^{-1}.
 \tag{12.13}
$$
The error is uniform on unit $b$ or follows in matrix norm by polarization. The displayed matrix factor has eigenvalues $d-1,-1$ (the latter with multiplicity $d-1$). The scalar prefactor is comparable in magnitude to $f^2 a^{-d-1}$ at fixed nonzero contrast. Hence the limiting derivative cannot annihilate $e$. This contradicts (12.10) and proves the assertion. This use of the matrix derivative permits circular polarization, even if its diagonal stress test in a single direction vanishes.

**Numerical.** [The cycle tests](../scripts/check_maxwell.py) enumerate the whole law of a six-site auxiliary projection problem, checking the adjoint plane, individual changes, conditional variances and additivity. On a cycle conditional differences are summed separately in a linear ordering to avoid assuming translation covariance of a cyclic ordering. [The stress checks](../data/check_bulk.txt) test the leading static calculation.
