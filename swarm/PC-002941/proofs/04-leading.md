# 4. A pointwise infinite-volume asymptotic

**Proved.** Use (1.1)–(2.1). Fix $a,b$ as there. Let $W\ne0$, $E>0$, $p^2=E-2W>0$, $2p\le q_0<1$, $|W|\le C p^2$ and $\epsilon=W^2/p\to0$. The slab contrasts can range over a compact subset of $(-1,\infty)$. Then
$$
 \boxed{\displaystyle
 \gamma(E)=\frac{W^4}{2p^2}\big(\mathcal S_{B(p)}(2p)+o(1)\big).}
 \tag{4.1}
$$
The error tends to zero uniformly subject to these restrictions. The coefficient uses (2.3), (2.11) and has the strictly positive lower bound (2.12). In particular the small correction in (4.1) cannot cancel the leading term. Consequences include the following.

* For each fixed $0<k<1/2$ the point exponent starts with $W^4\mathcal S_{B(k)}(2k)/(2k^2)$ as $W\to0$. For slabs it starts with $\lambda^4 b^4 k^6\mathcal S_{B(k)}(2k)/2$ as $\lambda\to0$.
* For any **fixed** $\lambda>-1$ other than zero, as $k\downarrow0$ the slabs satisfy
$$
 \boxed{\displaystyle
 \gamma(k^2)=
 \frac{b^4\lambda^4}{8(1+2b\lambda)}\mathcal S_D(0)\, k^6+o(k^6),\qquad
 \mathcal S_D(0)\ge 4(0.82)^2 a^2/12.}
 \tag{4.2}
$$
Here $D$ is the real variable in (2.8). This uses $p=k\sqrt{1+2b\lambda}$ and the continuity of the series. In particular every sufficiently small positive frequency has a positive rate. The order of limits in both statements is infinite length first.

The proof first bounds the error of introducing a small imaginary part of energy. This is important for a process with long, two-sided dependence. Even very accurate local approximations of the matrices need not approximate an infinite product in norm.

## 4.1 Spectral averaging at real energy

Let $E_l$ be the eigenvalues of the periodized problem with twist $i$ of Section 3. At a crossing $E_l=E$ as above, differentiate in the direction $\partial_*=\sum_{j=0}^{n-1}\partial_{A_j}$ keeping the physical contrast fixed. For all sufficiently small $\epsilon$,
$$
                 \partial_* E_l\ \ge\ c_0 W^2 .
 \tag{4.3}
$$
All constants here may depend on the fixed bounds in the theorem, never on $n$. The twisted eigenvalues are differentiable locally by simplicity. One can also see the nonzero energy derivative of the characteristic determinant from the resolvent identity in Section 3.3, since a simple twisted eigenvalue contributes a simple pole of residue one to its log derivative.

To prove (4.3), take a twisted solution. At this $E$ use the real coordinates $(u,u'/p)$, keeping the scale fixed during differentiation. The crossing form for any parameter $s$ at fixed old data $v_j$ is
$$
 \sum_{j=0}^{n-1} v_j^* M_j^T J(\partial_s M_j)v_j .
 \tag{4.4}
$$
Here star means conjugate transpose. The formula follows by differentiating the recurrence and telescoping the symplectic pairing with the old solution. For an eigenvalue branch the total derivative form vanishes because the end vectors have the same unit-modulus twist. For $s=E$, variation of (3.3) gives (4.4) equal to $-p^{-1}\int_0^n w|u|^2$. The form is unchanged on using the transformed solution with matrices (2.6) for a label derivative. The derivatives of the symplectic coordinate changes telescope by periodicity at the two ends.

Write $\xi_j=(\xi_{j,+},\xi_{j,-})^T$ for the transformed solution in the traveling basis. Put $S=\sum_j\|\xi_j\|^2$. By (2.6),
$$
 \left|\sum_j\overline{\xi_{j,+}}\xi_{j,-}\right|\le C\epsilon S/p .
 \tag{4.5}
$$
Indeed the corresponding product at the next boundary is $e^{-2ip}$ times the old one plus $O(\epsilon)\|\xi_j\|^2$, the sum is unchanged by the twist, and $|1-e^{-2ip}|\ge c p$. We have $p\ge c\epsilon^{1/3}$ by the assumed strength bound. Since $C^*JC=\operatorname{diag}(2i,-2i)$ for the basis matrix $C$ of Section 2, (4.4) for the label derivative equals
$$
 2\epsilon\sum_j \xi_j^*
 \begin{pmatrix}-\dot g_j&i\dot B_j\\ -i\overline{\dot B_j}&-\dot g_j\end{pmatrix}\xi_j
   +O(\epsilon(|W|+\epsilon)) S .
$$
The common leading off-diagonal $e^{-ip}$ costs only $O(\epsilon/p)S$ inside the sum by (4.5). Equations (2.9) give the remaining lower bound $(0.50-0.18)S$ there. Finally $\int w|u|^2\le C S$ by the physical bounded cell transfers and bounded endpoint transformations (initial $u'$ is $p$ times the second coordinate). Dividing the forms gives (4.3).

For $0<t\le\epsilon^2$ we claim
$$
 \nu_n([E-t,E+t])\le C W^{-2}\sqrt t .
 \tag{4.6}
$$
The same transversality applies throughout $[E-2t,E+2t]$ with comparable $W^2$. Indeed $p^2\gtrsim\epsilon^{2/3}$, the cutoff has slack, and for slabs $E$ is comparable to $p^2$. For points $W$ is constant. Choose a smooth function $\phi$ between zero and one, equal to one on the inner interval, supported in the outer one. Let $\Phi(x)=-\int_x^\infty\phi(s)\,ds$. Then
$$
 c_0' W^2\, n\,\nu_n([E-t,E+t])
   \le \sum_j \mathbb E\,\partial_{A_j}\sum_l\Phi(E_l).
 \tag{4.7}
$$
Only finitely many levels contribute uniformly for each $n$. Integrating in the one uniform label gives an endpoint difference divided by $a$. We bound each unnormalized trace difference by $C t R+C_M R^{-M}$ for any integer $R\ge1$.

Here are details including the long tails of (1.2). Change the cells at cyclic distance $\le R$ from $j$ first, then interpolate the positions in all other cells linearly to their final values. In the first change impose Dirichlet cuts at the ends of the changed region. This perturbs counts by at most two per cut by the form argument of Section 3.3. The unchanged part cancels, and both versions of the changed part have $O(R)$ levels below the fixed upper energy by the same comparison (if the whole circle changes, use (3.7) directly). Integrating the counts against $\phi$ gives $O(tR)$ for the trace difference.

In the second change all widths and separations stay admissible. The sum of the absolute position speeds over the remaining cells is $O_M(R^{-M})$ by the common majorant in Section 1, also for cyclic distance. To see the trace bound, normalize eigenfunctions in $L^2(w\,dx)$ and apply (4.4) in unscaled physical coordinates. On the compact energy range the contribution of cell $m$ to an eigenvalue derivative is at most
$$
 C\,(\text{sum of position speeds in absolute value there})\,
            (|u_l(m)|^2+|u'_l(m)|^2).
$$
This uses the bounded position derivatives of the physical transfer, so also covers moving atoms. The second factor summed over levels in the range is uniformly bounded at each $m$. Indeed evaluation of either trace is a bounded functional on this spectral subspace with bound independent of $n$. For a normalized linear combination, its first derivative is bounded in $L^2$ by (3.6) and the form bound, and its second derivative on the initial host quarter-cell is bounded in $L^2$ by the norm of the operator on the spectral subspace, using (3.3). The elementary interval trace inequality bounds both evaluations. Taking the squared norms of the two functionals in the eigenbasis proves the sum bound. This proves the asserted far contribution after integration. No local monotonicity in one label is needed.

Take $R=\lceil t^{-1/2}\rceil$ in (4.7) to obtain (4.6). The same estimate holds for a vague limit in (3.8), first for open intervals and then by slightly enlarging the radius. Thus with
$$
                    \eta=\epsilon^{12}
$$
one has
$$
 0\le\gamma(E+i\eta)-\gamma(E)
 \le C W^{-2}\sqrt\eta+C\eta^2/\epsilon^4=o(\epsilon^2).
 \tag{4.8}
$$
Indeed split the log integral in (3.8) into dyadic shells inside and outside $\eta$ up to $\epsilon^2/2$. The two numerical series are majorized by $\sum_{m\ge0}(m+1)2^{-m/2}$ and $\sum_{m\ge0}2^{-3m/2}$. On the remaining energies use (3.7). Finally $W^2=\epsilon p\gtrsim\epsilon^{4/3}$. This boundary estimate is pointwise.

## 4.2 A short expansion of the direction process

We state the elementary estimate in a form also useful for Maxwell stacks. Write $D_\theta=\operatorname{diag}(e^{i\theta},e^{-i\theta})$. Suppose the real unimodular matrices in the traveling basis are
$$
 D_\theta\begin{pmatrix}
  \alpha_j&\epsilon b_j\\ \epsilon\bar b_j&\bar\alpha_j
 \end{pmatrix},\qquad
 \alpha_j=\sqrt{1+\epsilon^2(|b_j|^2-h_j^2)}+i\epsilon h_j ,
 \tag{4.9}
$$
where $h$ is real, $b$ complex, both stationary centered, uniformly bounded and uniformly rapidly local in independent labels. Here $b_j$ is a matrix coefficient, distinct from the constant width $b$. Assume $\min_{m=1,2}|1-e^{2im\theta}|\ge c\epsilon$. An additive matrix error of norm $O(\epsilon^5)$ is allowed. Suppose the directions $(w_j,1)$ for these possibly perturbed matrices have $|w_j|\le1$, with the scalar factor of the second coordinate removed at each step. Call the log modulus of that scalar factor $G_j$. Either work in stationarity or start at zero at a fixed time index with a deterministic direction (here the time index is zero). In the latter case use time averages of expectations and assume $|w_j|=1$ for real input rays.

Let $L=\lceil\epsilon^{-1/8}\rceil$. The needed dependence hypothesis is that $w_{j-L}$ can be replaced, to uniform error $O(\epsilon^5)$, by a function of the initial direction and the labels of indices $\le j-\lceil3L/4\rceil$. Require this for $j\ge L$ in the initialized case. Under these conditions the mean log stretch, in stationarity or in the limit of long time averages, is
$$
 \frac{\epsilon^2}{2}\mathcal S_b(2\theta)+o(\epsilon^2).
 \tag{4.10}
$$
If the time average has no limit the same error bound holds for upper and lower limits. We include the proof to handle the dependence of the direction on the environment and the approach of the rotation to the identity.

Let $r_0=e^{2i\theta}$. Direct division and the expansion of the logarithm, uniformly on the closed disk, give
$$
\begin{split}
 w_{j+1}&=r_0\{w_j+\epsilon(b_j+2ih_j w_j-\bar b_j w_j^2)\}+O(\epsilon^2),\\
 G_j&=\epsilon\operatorname{Re}(\bar b_j w_j)+\epsilon^2
 \big\{|b_j|^2/2+\operatorname{Re}(ih_j\bar b_j w_j-\bar b_j^2w_j^2/2)\big\}
       +O(\epsilon^3).
\end{split}
 \tag{4.11}
$$
Products of at most two coefficients with indices $j-l$, $0\le l\le L/2$, can be factored from powers of $w_{j-L}$ in expectations to error $O(\epsilon^5)$, by truncating coefficients to radius $\lfloor L/10\rfloor$. A centered coefficient at $j$ factors with the same accuracy from products involving $w_{j-L}$ and a coefficient at $j-l$ for $L/2<l\le L$. These statements use disjoint labels and arbitrarily high polynomial decay. In particular replacing $w_j$ by $r_0^L w_{j-L}+O(\epsilon L)$ shows that any one centered coefficient at $j$ times a bounded fixed power of $w_j$ has expectation $O(\epsilon L)$. Thus for $m=1,2$ the mean moments satisfy
$$
 (1-r_0^m)\operatorname{Avg}\mathbb E w_j^m=O(\epsilon^2 L)
$$
by expanding the first recursion to first order. Here and below time averages may be taken first over $n$ terms with an additional $O((L+1)/n)$ boundary error, then $n\to\infty$ for each $\epsilon$. Equivalently take simultaneous subsequential limits of the finitely many bounded averages. Hence both moments are $O(\epsilon L)$. Factoring again eliminates the oscillatory terms of order $\epsilon^2$ in the second line of (4.11) up to $o(\epsilon^2)$.

For the linear term iterate the first recursion $L$ times, using the unperturbed rotation inside its first-order corrections. The result is
$$
 w_j=r_0^L w_{j-L}+\epsilon\sum_{l=1}^L r_0^l
  \{b_{j-l}+2ih_{j-l}r_0^{L-l} w_{j-L}
            -\bar b_{j-l} r_0^{2(L-l)} w_{j-L}^2\}
  +O(\epsilon^2 L^2).
$$
Multiply by $\bar b_j$. The first term has expectation $O(\epsilon^5)$. The terms involving powers of the remote direction after averaging cost $O(\epsilon^2L^2+\epsilon^5 L)$ by the two factorizations and the moment bounds. This is $o(\epsilon)$. The remaining sum is $\epsilon\sum_{l\ge1}r_0^l\mathbb E(\bar b_0 b_{-l})+o(\epsilon)$ by uniform covariance decay. This proves (4.10). For real products and unit circle directions the stretch indeed measures norm growth of a real ray since its two traveling coordinates have equal moduli. The log operator norm differs from the angular mean of the log stretch of a full product by a bounded constant. Project a uniform real unit vector onto a most expanded singular direction and use the integrability of $\log|\cos t|$. All bounds above are uniform in a deterministic initial direction.

## 4.3 Applying the estimate at small imaginary energy

Use (2.6) first at real energy. A constant real determinant-one conjugation $S=1+O(\epsilon/p)$ puts the mean of $M'_j$ into the form $d R(\theta)$ with $d>0$, $\theta=p+O(\epsilon)$, $d=1+O(\epsilon^2)$. To verify this, for $A=\mathbb E M'_j$ put $P=A-(\operatorname{tr}A/2)1$. Then $P=\sin p\, J+O(\epsilon)$, $\beta=\sqrt{\det P}=\sin p+O(\epsilon)>0$. The columns $e_1,-P e_1/\beta$ give a matrix near the identity, which can be scaled to determinant one. Since $P^2=-\beta^2 1$ this puts $A$ into the stated form, with $d=\sqrt{\det A}$. The determinant differs from one by $O(\epsilon^2)$ because the centered fluctuations are $O(\epsilon)$ and each determinant equals one. In particular $|1-e^{2im\theta}|\ge c p$ for $m=1,2$.

In the new basis we have exactly (4.9) with both coefficients centered, since a real unimodular matrix has conjugate entries across the antidiagonal in the sense of (4.9), and the mean after removal of the rotation is scalar. By (2.6)–(2.7),
$$
 b_j=B_j(p)-\mathbb E B_j(p)+O(|W|+\epsilon/p),\qquad |h_j|\le C .
 \tag{4.12}
$$
These coefficients have uniform rapid locality by the bounds on (2.6), including its remainder. Consequently $\mathcal S_b(2\theta)=\mathcal S_{B(p)}(2p)+o(1)$ by truncating the summable covariance tails and using (4.12) on a fixed number of lags.

Use exactly these real coordinate changes at energy $E+i\eta$, including the same real derivative scale $p$. The cell matrices change by $O(\eta/p)$ since physical derivatives are bounded and the scaling costs at most $1/p$. This is $O(\epsilon^5)$. The past ray of Section 3 on the lower slope half-plane gives a stationary direction $|w_j|<1$ because real changes of positive determinant preserve that half-plane and $C(w,1)^T$ has slope $i(w-1)/(w+1)$. Its mean $G_j$ is $\gamma(E+i\eta)$ by Section 3.2. All comparisons of log endpoint factors here need only be bounded at each fixed positive $\eta,p$.

We verify the dependence hypothesis directly. In **unscaled** physical coordinates, with the same disk coordinate, every past-ray step maps the disk into radius $1-c\eta$ by (3.4). Indeed $-\operatorname{Im}(\bar u u')$ is the difference of squared traveling moduli, and the output norm is bounded by a constant times the input norm. For fixed input the output disk coordinates of two such steps differ by at most $C$ times the change in the physical matrix. The denominator has a uniform lower bound by the inverse norm bound and the disk condition. Thus the disk metric distance of those two outputs is at most $C/\eta$ times that change, by integrating the length element on the straight segment. Subsequent common steps are nonexpanding in this metric.

Now replace all labels after $j-\lceil3L/4\rceil$ by a fixed value. At indices $i<j-L$ the physical matrices change by $O_M((1+j-\lceil3L/4\rceil-i)^{-M})$. Start far in the past with the same ray and telescope, then take the limit. The total change at $j-L$ is $O_M(\eta^{-1}L^{1-M})$ in disk metric. The final common real coordinate changes are disk isometries. Variation of the last bounded gauge $e^{W U_{j-L}}$ itself changes the Euclidean disk coordinate by $O_M(L^{-M})$ in scaled coordinates, since it is near identity with rapid locality and the remaining constant conjugation is bounded. This proves the dependence hypothesis by taking $M$ large, since $\eta=\epsilon^{12}$. There is no need to control the sensitivity of an infinite undamped product.

Equation (4.10) now gives (4.1) at $E+i\eta$ with coefficients evaluated at the real energy. Equation (4.8) brings it to the real line. This completes the proof.

**Numerical.** The tests of twist derivatives and oscillatory cross terms are in [check_1d.txt](../data/check_1d.txt). The window estimate (4.6) and the asymptotic are proved by the bounds above, not inferred from those tests.
