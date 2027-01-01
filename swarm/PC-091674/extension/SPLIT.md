# Trading calibration photons against scene photons under unknown rotations

**Theorem 28. Proved.** In experiment 2 of [B7](REFERENCES.md) the two-budget condition (J1) is also sufficient up to a constant. It holds even with only the mean power bound $\mathbb E\|U-I\|^2\le z\le1/64$ in the upper bound. Here we use the probe commands allowed by [B8](TRAINING.md). [B11](POINTS.md) proves that the extra options are dispensable. Only point inputs on the object support are needed for $z\le e^{-L/2}$. The converse allows arbitrary individual probes with independent idlers under the almost-sure power cap. In detail put
$$
 \begin{gathered}
 A=1/s_k,\quad \alpha=\min\{\sqrt z,1/\sqrt P\},\quad
 \omega=\sqrt z\,\alpha,\quad y=z+N\omega^2,\\
 h(y)=\min\{i\ge0:s_i^2\le y\},\qquad d_y=(l-h(y))_+.
 \end{gathered}
$$
At $P=0$ take $\alpha=\sqrt z$ and at $y=0$ take $d_y=0$. For the prescribed uniform risk it suffices that
$$
        \sqrt N\ \ge\ C_\tau\left(A+
                    \frac{\sqrt{my}}{(1+d_y)S}\right).              \tag{J13}
$$
Here $N,P$ are the actual detected resources. Thus the no-reference intermediate law (J2) holds for unknown rotations too. A law with arbitrary **coherent** mean displacement has the same two-resource criterion as stable background replacement. One may not infer this by replacing a rotation with a contamination of the same power. Its first-order error on a field is typically larger.

**Idea.** A preliminary scene fit can be wrong by order $\sqrt z$ in trace norm. But its errors in any sufficiently high row are exponentially smaller, by the constraints on the coherences of an image. In the final measurement remove the terms between the fitted bright space and the high rows, and put back their ideal prediction. The remaining important uncalibrated effect is quadratic, so on a point probe use an observable with nearly zero noise on that point. A new weighted estimate in [B10](WEIGHTED.md) makes the linear errors on the low output rows affordable. The two projections used in modifying the detector need not commute.

## 1. Reduction and required observable costs

For $z\ge e^{-0.999L}$ use B8 directly. Indeed $T_m(z)^2\asymp z/(mS^2)$ on this range by (F1). By (J13), $N\gtrsim C_\tau^2 z/(m S^2)$ and $\omega\lesssim\sqrt m S/C_\tau$. Since $z/(\sqrt m S)\to\infty$, this also implies $P\gtrsim C_\tau^2 z/(m S^2)$. Taking the constant large supplies both batches of B8. This includes all applications of the wider probe option.

Assume henceforth $z<e^{-0.999L}$. Let $J=\lfloor m/20\rfloor$, let $\Pi$ be the Legendre projection through $6m$ as in B2, and write $H$ for the projection on degrees $J$ to $6m$, $F=\Pi-H$. For $K=\Pi K\Pi$ Hermitian put
$$
   r=r(K)=\sup_{|x|\le\Delta}\|K e_x\|,\qquad
   r_0=r_0(K)=\sup_{|x|\le\Delta}\|F K e_x\|,\qquad B_K=\|K\|.
$$
We use three error weights
$$
     u=N^{-1/2}+e^{-0.502L},\qquad
     v=\sqrt{z/N}+\omega+e^{-1.004L},\qquad \alpha .
$$
B10 proves there are compressed observables $K_i$, vector multipliers $a_i$ and a known vector offset giving $o(1)$ uniform vector bias on the ideal image, with
$$
  \sum_i \|a_i\|\big(u r(K_i)+v B_{K_i}+\alpha r_0(K_i)\big)
    \ \lesssim\
     u A+\frac{\sqrt m\,v}{(1+d_{(v/u)^2})S}
                      +\alpha A\,\sigma_m,\qquad
        \sigma_m=e^{-c m}(4\Delta)^{c m}                           \tag{J14}
$$
for an absolute $c>0$. The list and the weights are independent of the fit.

The right side is $O(1/C_\tau)+o(1)$. To check this, $A=\exp(L/2+o(L))$ uniformly, by Stirling with rounding, and $\alpha^2\le\omega\lesssim \sqrt m S/C_\tau$. Thus $\alpha A\lesssim\sqrt{m s_l/s_k}\lesssim m/\sqrt\Delta$ by B1, so the last term tends to zero. The first follows directly from (J13). In the middle term, $v\le e^{-1.001L}$ is negligible since $S=e^{-L+o(L)}$. Otherwise $v\asymp\sqrt{y/N}$. When $N^{-1/2}\ge e^{-0.502L}$ use monotonicity and scaling of (S5.1), or (F1), since $v/u\asymp\sqrt y$. When $N^{-1/2}<e^{-0.502L}$ we have $v/u\ge e^{-0.499L}/2$. Therefore $d_{(v/u)^2}\gtrsim m$ by Stirling, giving the result since $d_y\le l$. This explains why the small extra terms in $u,v$ can be absorbed even with unlimited scene data.

## 2. A preliminary fit from the scene alone

Write $\rho=\rho_\mu$ and $\mathcal E$ for the actual channel. On trace-class inputs,
$$
 (\mathcal E-I)(X)=Y X+X Y^*+\mathcal Q(X),\qquad
 Y=\mathbb E(U-I),\quad \|Y\|\le\sqrt z,\quad
 \|\mathcal Q\|_{1\to1}\le z ,
$$
by expanding $(I+(U-I))X(I+(U-I))^*$. Split off a fixed positive fraction of scene resources. We can choose a probability $\widehat\mu$ on the support such that, with $\widehat\rho=\rho_{\widehat\mu}$ and $D=\rho-\widehat\rho$, except for probability at most $e^{-m}$,
$$
           \|D\|_1\le e^{-0.499L},\qquad
           \|H D\|_1\le e^{-0.523L}.                              \tag{J15}
$$
The choice can be measurable with finite support, as in A5 and B8.

Here are details of the gain on the high rows. Set $t_j=\Delta^j/j!$. Use B8 §1's single and two-index tests on the scene alone. On any normalized point wave its Legendre tail from $j$ has norm at most $t_j$ by Taylor orthogonality. For each pair of tested indices with minimum $q$, the change from the ideal probabilities is bounded by $C(\sqrt z\,t_q+z)$ and the actual probabilities by $C(t_q+\sqrt z)^2$ by the field expansion. Thus, with the stated simultaneous probability, the differences between measured and **ideal** entries through $6m$ are bounded by
$$
              \mathcal P\{(\sqrt z+N^{-1/2})t_q+z+1/N\}
$$
by polarization, (K7) and polynomial splitting, with $\mathcal P$ polynomial in $m,1+L$. Fit the ideal probabilities to this accuracy by minimizing the largest normalized residual with these weights. The true input witnesses feasibility up to the common polynomial factor. Hence $D$ itself satisfies these bounds up to polynomial factors. This gives the trace bound in (J15), since $\sqrt z\le e^{-0.4995L}$, $N^{-1/2}\le e^{-L/2+o(L)}$, and the ideal trace tail outside $\Pi$ costs $O(t_{6m+1})$.

For a row $i\ge J$ and any column $j$ in the compressed square, (F6) bounds the entry by $3^{3m}$ times the supremum of the balanced entries with smaller index at least $\lfloor J/2\rfloor$. Apply the fitted bounds there or the ideal tail estimate if outside the square. Since $t_{\lfloor J/2\rfloor}=\exp(-0.025L+o(L))$ and $m=o(L)$, summing absolute values gives the second bound. The step uses the fact that $D$ is a signed *ideal* image, even though the data used to choose it were noisy.

We will also need
$$
 \begin{aligned}
      \|K F\|&\lesssim e^{0.101L} r+e^{-0.024L} B_K,\\
      \sqrt z\,\|K D\|_1+z B_K\|D\|_1
            &\lesssim e^{-0.502L}r+e^{-1.004L}B_K.                \tag{J16}
 \end{aligned}
$$
For the first inequality expand $F$ in the synthesis vectors of B1 §4 as in (J10). Through $2J$ the sum after applying $K$ has norm at most $C r/s_{2J}$ by the weighted square sum there. Beyond $2J$ the inverse coefficients on columns $i<J$ in rows $j>2J$ have modulus $\lesssim\sqrt{s_j/s_i}$ by (F4), up to bounded diagonal factors. Their Hilbert–Schmidt norm is at most $e^{-0.025L+o(L)}$. This proves the first inequality. Insert $F+H$ to the right of $K$ and use (J15) for the second.

## 3. Remove bright-to-high coherences in the final measurement

Condition on the preliminary fit. Define $P_b$ to be the spectral projection of $\Pi\widehat\rho\Pi$ on eigenvalues at least $e^{-0.02L}$. Then
$$
 \|K P_b\|\le e^{0.01L} r,\qquad
 \|H e_x\|\le t_J=e^{-0.05L+o(L)}
$$
on the support. The first bound follows by $\operatorname{tr}K^2\widehat\rho\le r^2$. Put
$$
           R=P_b K H+ H K P_b,\qquad K'=K-R .
$$
On fresh scene photons measure $K'$ by its spectral resolution, and add the **known conditional** $\operatorname{tr}R\widehat\rho$. For the ideal scene the bias is bounded by $2\|K P_b\|\|H D\|_1\le 2e^{-0.513L}r$. For the actual scene the raw root second moment of the measured variable is bounded by $C(r+\sqrt z B_K)$. To see this, first use the ideal distribution. The term $P_b K H$ has point norm at most $e^{0.01L}r t_J$. The other term obeys
$$
  \|H K P_b\rho^{1/2}\|_{\rm HS}^2
     \le \operatorname{tr} K^2P_b\widehat\rho P_b
                        + \|K P_b\|^2\|D\|_1\le C r^2
$$
by commutation on $\Pi$. Now apply the field triangle inequality with $\|K'\|\le3 B_K$. The known additive constant does not have to be estimated by random setting selection.

The channel shift of the mean on $D$ itself is negligible,
$$
 \left|\operatorname{tr} K'(\mathcal E-I)(D)\right|
           \lesssim e^{-0.502L}r+e^{-1.004L} B_K .                 \tag{J17}
$$
For the $K$ term apply (J16). For $R$ use $\|R\|\le2e^{0.01L}r$, (J7) and (J15).

It remains to estimate the channel shift on $\widehat\rho$. Generate an in-support point probe $\phi=e_x$ at random from the fitted probability. Set
$$
 h_\phi=H K\phi,\qquad
    V_\phi=|h_\phi\rangle\langle\phi|+|\phi\rangle\langle h_\phi|,
       \qquad B_\phi=K-V_\phi .
$$
We claim
$$
 \left|\operatorname{tr} K'(\mathcal E-I)(\widehat\rho)
   -\mathbb E_\phi\operatorname{tr} B_\phi
                              (\mathcal E-I)(|\phi\rangle\langle\phi|)\right|
                       \lesssim e^{-0.502L}r .                   \tag{J18}
$$
For the quadratic channel term it suffices to use $z(\|R\|+\sup\|V_\phi\|)$, since $K$ cancels. For the linear term take twice the real part of the expected pairing of $Y\phi$ with
$$
 (V_\phi-R)\phi
       =H K(I-P_b)\phi-P_b K H\phi+\phi\langle h_\phi,\phi\rangle .
$$
The last two terms cost at most $C\sqrt z(e^{0.01L}+1)t_J r$. For the first use a trace pairing, bounding it by $\sqrt z\|H K(\Pi-P_b)\widehat\rho\|_1$. For $C=\Pi\widehat\rho\Pi$ the part within the compression satisfies
$$
 \|H K(\Pi-P_b)C\|_1
   \le \|H K C^{1/2}\|_{\rm HS}
           \|(\Pi-P_b)C^{1/2}\|_{\rm HS}
   \le r\sqrt{6m+1}\,e^{-0.01L} .
$$
This uses commutation, the spectral threshold and the dimension of the compressed space. For the uncompressed remainder use
$$
    \|H K(\Pi-P_b)\widehat\rho(I-\Pi)\|_1
      \le \|H K(\Pi-P_b)\widehat\rho^{1/2}\|_{\rm HS}
                        \|\widehat\rho^{1/2}(I-\Pi)\|_{\rm HS}
      \le r t_{6m+1} ,
$$
since $(\Pi-P_b) C(\Pi-P_b)\le C$. This proves (J18).

## 4. Pilot use and joint risk

By construction
$$
       \|B_\phi\|\le3B_K,\qquad
       \|B_\phi\phi\|
          \le r_0+t_J r .
$$
If $Pz\ge1$, measure $B_\phi$ on the point pilots, with the setting conditioned on the commanded point. Subtract their measured average and add the conditional ideal average, known from the finite fit. By the field bound the root variance cost of this subtraction before allocating settings is at most
$$
       (r_0+t_J r+3\sqrt z B_K)/\sqrt P
                    \lesssim \alpha r_0+u r+v B_K .
$$
Here $P^{-1/2}=\alpha\le\sqrt z$ and $\sqrt{z/P}=\omega$. If $Pz<1$ do not use pilots. The omitted expectation of the channel difference for $B_\phi$ costs at most
$$
        2\sqrt z(r_0+t_J r)+3z B_K
                    \lesssim \alpha r_0+u r+v B_K
$$
by expansion, now with $\alpha=\sqrt z,\omega=z$. This also covers the ideal case.

Combine the measurements with the vector multipliers and offset. Use the probabilities proportional to $\|a_i\|(u r_i+v B_{K_i}+\alpha r_{0,i})$ separately in the fresh scene and any pilot batch. Use the inverse probability weights and detected-resource normalizations of B1 and B8 only on the measured means. This gives total conditional root variance bounded by a constant times the sum in (J14), by the raw moment bounds. The conditional bias has the same bound plus $o(1)$ by (J15)–(J18), including in the case without pilots. Projection to the ball of B8 controls the exceptional event. Choosing $C_\tau$ sufficiently large proves (J13) and the theorem. All uses of counts can be made with flagged erasure or independent Poisson sampling as in B7. The argument did not require a lower bound on the eigenvalues of the object's state or on its density.

