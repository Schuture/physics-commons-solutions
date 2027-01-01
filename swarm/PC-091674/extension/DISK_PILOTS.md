# Scene photons, reference photons and drift on a disk

**Theorem 34. Proved.** In the disk model of [B12](SECTORS.md) use the unknown rotations with the drift option of [B15](ENTANGLED.md), or the unknown replacement exposure and blank of [B7](REFERENCES.md). In the rotation upper bound use only reference points on the disk and assume the mean power bound. The necessity allows arbitrary adaptive entangled pilots as in B15 and holds with the almost-sure power cap. No detector noise beyond the independent losses is assumed. Write $N,P$ for detected resources in the two batches, fixed with flagged erasures or Poisson in incident counts as before. Let $z$ be the power or replacement parameter and let $b$ be the appropriate drift bound (zero in the stable case). Use the same $\omega=\min(z,b+\sqrt{z/P})$ as before with $\omega=z$ at $P=0$.

Take any nonempty subset of the normalized real Zernike coordinates of degree $m$. Write
$$
           X=\max W_{m,h},\qquad Y=\max (W_{m,h}/V_{*,m,h})
$$
over the requested coordinates, with the scales of [B13](PARITY.md). For the entire vector through degree $m$ use $X=1/S,\ Y=1/s_k$. There exist fixed constants $c,C>0$, independent of the widths, powers and budgets, such that for the fixed loss tolerance
$$
 \begin{array}{ll}
 \text{necessary:}& N\ge c m^{-C}(Y^2+zX^2),\qquad X\omega\le C m^C,\\
 \text{sufficient:}&N\ge C m^C(Y^2+zX^2),\qquad X\omega\le c m^{-C}.
 \end{array}                                                       \tag{Z61}
$$
There is no hidden power of $1/\Delta$ in this result. The sharp window within those polynomial factors, resolved on the interval by B7–B11 and B15, remains open here.

For example, without drift and at fixed width the point-reference requirement for a single degree changes over angular order. If $z W_{m,h}$ grows faster than powers of $m$, the necessary and sufficient reference budget at polynomial precision is $zW_{m,h}^2$, independent of increases in $N$ past the first threshold. If $z W_{m,h}$ tends to zero faster than inverse powers, no references are needed to this precision. In particular with $z=e^{-D_m-\xi m}$ as in (Z4), for $h/m\to v$ the first case applies if $H_v>\xi$, the second if $H_v<\xi$. Holding a reference budget fixed can thus remove only part of a degree from the attainable set, even with unlimited scene data.

## 1. Necessity, and the replacement upper bound

The first bound follows from B12 and B13, allowing the channel to be given. Reference operations for a given channel can be simulated. For the second choose the single angular shape with largest $W$ or the most radial shape at degree $m$ in the full-vector case. Its B12 §2 signed hard pair has an ideal difference $Z$ of trace zero and trace norm $\preceq1/X$. Use this **entire** difference as the hidden trace part of B7, with no residual in the scene. If $X\omega$ exceeds a sufficiently large fixed power of $m$ times a large constant, $\|Z\|_1\le c_0\omega$ with arbitrarily small fixed $c_0$. The two unknown backgrounds of B7 §3 or the two rotation laws of B15 then give identical scene outputs and total reference trace distance less than $1/2$, including the drift case. For B15 the top-eigenvalue condition holds since the second moment of $x\cdot t$ on the pupil disk is $|x|^2/4\le1/64$. The testing separation of one on a normalized coordinate proves the second bound.

For the replacement model the observables of B12–B13 have operator norms $\preceq X$ and point rms $\preceq Y$. These bounds hold individually for the top-degree objectives, with polynomially many tests. For the full vector include also $m/2\le j\le m$, using $W_{j,h}\le 1/S$ and (Z13), or (Z17) with the same estimates. Lower degrees use the A1 construction at $\lfloor m/2\rfloor$ and have both norms at most $e^{L/2+o(L)}$ and point rms $e^{L/4+o(L)}$, strictly affordable. Use the blank subtraction of B7 §1 or ignore the blank for $\omega=z$. The resulting rms beyond ideal bias is at most a fixed polynomial times
$$
                    (Y+\sqrt z X)/\sqrt N +\omega X .
$$
Polynomial splitting, the bias estimates already proved there and choice of the powers in (Z61) give the claim. A fixed fraction of the risk can be reserved for the entire lower-degree block.

## 2. Rotations when both batches can afford the calibrated count

First take a single target and write $m$ for its degree, $X=W_{m,h},Y=X/V_{*,m,h}$. Put $M_*=Y^2+zX^2$. We will prove the upper bound with ideal observable bias $o(m^{-3})$ and an additional rms at most $m^{-4}$ for large $m$. All resource factors can be inflated by fixed powers of $m$. In estimates of statistical errors these fixed polynomial losses are independent of the final choice of resource multipliers.

When both budgets permit $M_*$ multiplied by sufficiently high powers of $m$, and $b X$ is smaller than a sufficiently small inverse power of $m$, use B12 §5, including the B13 observable where necessary. To spell out the drift modification, interpolate the responses of the scene channel at the point commands. For any effect the extra deterministic error is at most $b$. For the test of $K$ itself, $\|K\|\preceq X$, the extra error in mean is at most $b\|K\|$ and its root second moment increases by at most $\sqrt b\|K\|$. The latter divided by $\sqrt M$ is bounded by $(b+1/M)\|K\|$ for equal batch size $M$. Use the same estimates on the individual spectral effects with the polynomial number of eigenvalues, or multiply by their weights as in (Z14). Thus on the simultaneous good event the trace-norm fit bound of B12 §5 becomes $\preceq1/\sqrt M+b$. Applying (J7) to the fitted difference and using the additional $K$ test with the displayed error gives ideal expectation accuracy
$$
        \preceq (Y+\sqrt z X)/\sqrt M + X/M+bX .
$$
Here (Z17) gives $Y^2\gtrsim m^{-C}X$, sufficient for the $X/M$ term. Use $M$ equal to a fixed large polynomial times $M_*$, so all projection tails in that argument remain negligible. This proves the stated accuracy by projection and the exponential exceptional probability of B12. If $b$ can exceed $\omega$ because $\omega=z$, this procedure will only be used after cases without pilots have been treated.

For $z\ge e^{-0.999L}$ this always proves sufficiency. Indeed uniformly $X=e^{L+o(L)},Y=e^{L/2+o(L)}$ by Stirling and (Z17). Hence $zX$ grows faster than every power of $m$, $M_*\asymp z X^2$ and the sufficient conditions in (Z61) force $\omega<z$, $b\le\omega$ and an adequate pilot budget since $P\ge z/\omega^2$.

For $\Delta\ge m^{-B}$ with any fixed $B$ we also have $Y^2\equiv_p X$. Choose a large fixed $A$ in advance. If $z X\le m^{-A}$, measure the ideal $K$ on the scene directly. The unknown mean change is at most $2\sqrt z\,r(K)+z\|K\|$ by the field expansion of B9, hence $\preceq\sqrt{zX}+zX$ with exponents independent of $A$. Its raw second moment is $\preceq M_*$. This gives the desired accuracy for $A$ large. Otherwise choose the powers in (Z61) larger still. They force $\omega<z$ and $P\ge z/\omega^2$ supplies any required fixed polynomial multiple of $M_*$, since $M_*/(z X^2)\preceq1+m^A$. This handles all moderate widths.

## 3. A fit on the disk using only scene photons

For the remaining case take
$$
       z<e^{-0.999L},\qquad \Delta<m^{-B}
$$
for an absolute sufficiently large $B$. The powers needed below to construct the observables are independent of $B$ once $B$ is large. Let $\Pi$ be the disk-polynomial projection through $6m$, $\Pi_{\rm hi}$ the part of that projection on degrees at least $J=\lfloor m/20\rfloor$, and $\Pi_{\rm lo}=\Pi-\Pi_{\rm hi}$. For the ideal scene $\rho_\mu$ fit another ideal scene $\widehat\rho$ from a separate portion of the **noisy scene** data. As in (J15), except for probability $e^{-m}$, one can arrange
$$
 D=\rho_\mu-\widehat\rho,\qquad
       \|D\|_1\le e^{-0.499L},\qquad
       \|\Pi_{\rm hi}D\|_1\le e^{-0.523L}.                         \tag{Z62}
$$
Here is a direct proof of the needed high-row suppression in multiple dimensions.

Use the one- and two-mode tests of B9 §2 in the real Zernike basis through $6m$. The ideal point tail from degree $i$ has norm at most $t_i=\Delta^i/i!$ by Taylor approximation along the point direction. Therefore the fitted signed difference has matrix entries for a pair of modes of degrees $i,j$ with $q=\min(i,j)$ bounded by
$$
      m^C\{(\sqrt z+N^{-1/2})t_q+z+1/N\}.
$$
As in B9 the true ideal image witnesses these tolerances before fitting, by polarization and (K7) with exponent a multiple of $m$. There are only polynomially many tests. A finite atomic approximate fit may be used. The first bound of (Z62) follows by summation and the tail outside $\Pi$, since $N^{-1/2}\le e^{-L/2+o(L)}$.

The pupil kernel of $D$ is a function of $s-t$. Truncate its Taylor series in $s-t$ through $6m$ with uniform error $e^{-6L+o(L)}$. In the matrix of this polynomial the entries whose **both** degrees are at least $J'=\lfloor J/2\rfloor$ have size at most $e^{-0.5245L+o(L)}$, using $t_{J'}=e^{-0.025 L+o(L)}$. Thus every monomial coefficient $s^\alpha t^\beta$ with both degrees at least $J'$ has that bound times $e^{O(m)}$. Indeed only Zernikes of at least the respective degrees can contribute, and each has coefficient sum at most $C^{6m+1}$ by the radial formula before (Z7) and expansion of the angular powers in Cartesian coordinates. For any monomial with $|\alpha|+|\beta|\ge J$, redistribute the powers of $\alpha+\beta$ among the two arguments to give both degrees at least $J'$. Because the polynomial is in the difference variable, the old coefficient is up to sign the new one times a ratio of multi-binomial coefficients of absolute size at most $2^{6m}$. Thus **all** coefficients from total degree $J$ up satisfy the bound with the same $o(L)$ precision. Lower totals integrate to zero against any row of degree at least $J$. Summing over the polynomially many monomials, rows and columns proves the second bound of (Z62) by $m=o(L)$. This argument is also available on an interval.

## 4. The required weighting is automatic for the small-width disk observable

Use the sum $K$ of B13 §4 for the target, leaving off the known mass offset. For large enough fixed $B$ we have
$$
 \begin{aligned}
      \|K\|&\preceq X,\qquad r(K)=\sup_{|x|\le\Delta}\|K e_x\|
                                                           \preceq Y,\\
      \|K\Pi_{\rm lo}\|&\le e^{-0.04L} X,\qquad
          \sup_{|x|\le\Delta}\|\Pi_{\rm lo}K e_x\|
                                             \le e^{-0.04L} Y .   \tag{Z63}
 \end{aligned}
$$
For the last two estimates consider each product for row $u$ in (Z26). Its two pupil vectors are dual rows to the columns $w_\alpha$ of (Z18) with the corresponding inverse scale. Within a fixed signed angular order, the inverse triangular matrix still has off-diagonal entries bounded by $C(C\Delta^2)^a$ across $a$ degree steps of size two. Indeed expand the inverse by increasing paths. The sum over compositions of $a$ costs at most a constant to power $a$ by (Z19)'s pupil-side proof and the bounded pivots. The row synthesizing order $i$ thus has projection on degrees below $J$ of norm at most $C(C\Delta)^{i-J}/\lambda_\alpha$ for $i\ge J$. The same holds for the conjugate row. Projecting the output of either outer product onto $\Pi_{\rm lo}$ gains this factor relative to the vector norm **bound** used in (Z26), for both the operator and point rms proofs. For $u\ge m/2$, $i\ge m/4-1$, giving a gain at least $e^{-0.15L}$ in these upper bounds for large $B$. The weighted sums preserve this by (Z28) and the inverse-row estimate following it.

For $u<m/2$ no projection gain is needed. The weights times the (Z26) bounds are at most their top-degree bounds times a polynomial and
$$
                   (m^C\Delta)^{(m-u)/2}
$$
by (Z28), including the fixed powers in the inverse weights. Taking $B$ sufficiently large makes this factor at most $e^{-0.15L}$. These estimates use true point amplitudes, whose replacement errors in B13 stay negligible. Alternatively the same projected vectors can be used against the true wave, with the explicit $6m$ tail multiplied by the product norm. This proves (Z63) after absorbing polynomial factors.

## 5. Using the fitted bright space

We detail the transfer of B9 §§3–4 to make clear where the odd width scale is gained. Let $P_b$ denote the spectral projection of $\Pi\widehat\rho\Pi$ on eigenvalues at least $e^{-0.02L}$, with the subscript indicating the bright space. Put
$$
 H=\Pi_{\rm hi},\quad R=P_b K H+H K P_b,\quad K'=K-R .
$$
As there, $\|K P_b\|\le e^{0.01L}r(K)$, $\|H e_x\|\le e^{-0.05L+o(L)}$. Measure $K'$ on fresh scene photons and add the predicted ideal mean of $R$ under $\widehat\rho$. The resulting root variance is $\preceq (Y+\sqrt z X)/\sqrt N$, by the two second-moment inequalities of B9 §3. Those inequalities use only the spectral threshold, the point tail and the bound on $\|D\|_1$ in (Z62). The lost ideal expectation $\operatorname{tr}R D$ is bounded by $2e^{0.01L}r(K)\|H D\|_1\le e^{-0.013L+o(L)}$.

For the perturbation of $D$, the field expansion gives
$$
 \begin{aligned}
   \big|\operatorname{tr} K(\mathcal E-I)(D)\big|
    &\le 2\sqrt z\big(\|K\Pi_{\rm lo}\|\|D\|_1+
                             \|K\|\|H D\|_1\big)+z\|K\|\|D\|_1\\
    &\le e^{-0.02L}
 \end{aligned}
$$
by (Z62)–(Z63), $X=e^{L+o(L)}$ and the power cap. The analogous term for $R$ is bounded by $4\sqrt z\, e^{0.01L}r(K)\|D\|_1$. Thus the only significant remaining error is $\operatorname{tr}K'(\mathcal E-I)(\widehat\rho)$.

On point inputs $\phi=e_x$ drawn according to the fit use
$$
        B_\phi=K-|H K\phi\rangle\langle\phi|
                      -|\phi\rangle\langle H K\phi| .
$$
By (J18) of B9 the desired error is the average shift of this pilot observable under $\mathcal E$, up to $e^{-0.502L}O(r(K))$. For clarity the only dimension factor in that comparison is $\sqrt{\operatorname{rank}\Pi}=O(m)$ multiplying $e^{-0.01L}$ in the bound on the unpredicted faint part of the fitted state. Together with $\sqrt z\le e^{-0.4995L}$ this is still negligible. The tail outside $\Pi$ is $O(t_{6m+1})$ as before. Moreover
$$
        \|B_\phi\|\preceq X,\qquad
        \|B_\phi\phi\|\le e^{-0.04L}Y+t_J r(K)
                                             \le e^{0.46L+o(L)}
$$
by (Z63). When $\omega=z$ omit this pilot step, at bias at most
$2\sqrt z\, e^{0.46L+o(L)}+C m^C z X$ by the field expansion. Otherwise $b\le z,\ P^{-1/2}\le\sqrt z$. Measure $B_\phi$ on the references, subtract their measured mean and add the known ideal average. The error in this correction has rms at most
$$
     \frac{e^{0.46L+o(L)}}{\sqrt P}
                    + C m^C (b+\sqrt{z/P})X ,
$$
as in B15 by (Z58). In either case (Z61) with sufficiently high powers proves the required accuracy. Projection on the polynomial-size target ball controls the exceptional event. This finishes the single-coordinate proof.

## 6. Several coordinates

Distribute resources among the polynomially many desired coordinates. Reducing $P$ by a factor $A\ge1$ increases $\omega$ by at most $\sqrt A$. For the full vector both scales in (Z61) dominate the individual scales through degree $m$ up to polynomials by (Z17) and B12 §3. Thus the proof covers all degrees at least $m/2$, giving negligible total error. For the lower-degree block, if $z<e^{-0.999L}$ the A1 observables stated in §1 have negligible unknown-rotation error $2\sqrt z\,r(K)+z\|K\|$, and fit within the budget. Use the corresponding construction with a small fixed tolerance for this block. At larger $z$ both budgets are available as in §2, with $b\le c m^{-C}/X$. Use the fitted procedure there for those lower observables as well. The precision needed is weaker than for the top degree since their operator norms and point rms are smaller by exponential factors. The same $6m$ and $10m$ truncations suffice. This proves the full result.

