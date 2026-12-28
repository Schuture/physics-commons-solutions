# Polynomial sampling at every inverse-power approach to the transition

**Proved with the first integer certificate in the macroscopic spin estimate.** Suppose the parameters approach any positive critical point as in [window.md](window.md). For **each fixed** $\xi>0$ the full lossless mask law admits a polynomial classical sampler with vanishing Haar mean TV at
\[
                        (\Delta_m)_+=O(m^{-\xi}).                 \tag{1}
\]
For each such sequence and fixed tolerances this gives the all-size existence conclusion by finite fallback as in [secondstep.md](secondstep.md). The degree depends on $\xi$. The proof is asymptotic and does not furnish a uniform finite switch size or a polynomial bound as $\xi\downarrow0$.

We make a fixed number of matches in the internal isometry of a clicked plane. Detector-side directions are products of previously revealed columns. After each such match, on the other side we choose modes according to the covariance of the remaining squeezed light. The photon counts on these modes are auxiliary proof variables. All their values are included in the actual estimator.

## 1. Scales and likelihood

Reduce $\xi$ if needed so $0<\xi<0.01$. For $\Delta_m<m^{-0.17}$ use [thirdstep.md](thirdstep.md) with its power slack. In the remaining range take counts on the same central windows as there, allowing arbitrary inverse polynomial error or a log factor over the standard deviations. Write $n$ for the even total and $h$ for click count. Use the positive curvature $\eta=F''(n/m)\asymp\Delta_m$ in window.md, $a_0=\xi/2$ and $b=a_0/1000$. Then
\[
    m^{-0.18}\le\eta\le m^{-a_0},\qquad
    L=\left\lceil\frac{\log m}{2\log(1/\eta)}\right\rceil,\quad
        m\eta^{2L+1}\le\eta,\qquad m\eta^{L+1}\ge m^{0.14}.        \tag{2}
\]
Here $3\le L\le 1+1/(2a_0)$ and the last inequality uses $\sqrt m\,\eta^2\ge m^{0.14}$. The power comparisons defining $L$ can use rational arithmetic on the dimension and number ratios entering $\eta$.

Use $D=D_n(h)$, $D_j(B)=\binom{B+j-1}j$, $M=P_{\rm all\ clicks,n}/\binom{n-1}{h-1}$. The likelihood at fixed mask and total is $T L_{\rm in}$ with
\[
       T=g_{n/2}/G_{n/2},\qquad
       L_{\rm in}=D\operatorname{tr}(M V|\psi\rangle\langle\psi|V^\dagger).
\]
Here $T$ is the containment tilt, $\psi$ the normalized projected vector in its Takagi frame, $V$ the uniform internal isometry acting in Fock space as in [containment.md](containment.md). Impose the good-plane estimates in Section 1 of thirdstep.md with any fixed inverse polynomial failure probability under $T$. Their proof in Section 1 of secondstep.md needs $\eta\to0$ and the lower scale bound there, satisfied by (2). Thus the gap is at least $c\eta^2$ and the leading occupation $\ell$ is $O(m\eta)$ with superpolynomial probability by (3) of [residual.md](residual.md).

## 2. A record of matches

We have orthonormal frames on the two sides matched by $V$. A new direction in the remaining space is chosen on one side based only on known matches, plane data and independent coins. Reveal its mate. Under uniform $V$ this mate is uniform on the complementary sphere and the unrevealed isometry stays Haar by invariance. At length $l$ set $B=h-l$. Let $\psi_A$ be the component of the input with matched occupations $A$ and $M_{A'A}$ the output blocks in these coordinates. Set $r=n-|A|$ and
\[
           Z_A=\frac{D}{D_r(B)}\|\psi_A\|^2 T_A,\qquad
                         T_A=\operatorname{tr}M_{AA}.             \tag{3}
\]
Impossible labels have zero weight.

The uniform-record law times counting measure on $A$, weighted by $Z_A$, is a probability law. We call it the diagonal law. Given the old record and label, take the normalized input $\sigma=|\psi_A\rangle\langle\psi_A|/\|\psi_A\|^2$ and output $\mu_A=M_{AA}/T_A$. Draw the new number $v$ by measuring the chosen direction on its side. On the other side draw the mate from the sphere tilted by its probability of $v$ divided by $p_F^r(v)=D_{r-v}(B-1)/D_r(B)$. Take normalized blocks at that count and continue. Indeed the ratio in (3) at successive lengths is precisely the product of the two probabilities divided by $p_F^r(v)$. The one-copy twirl normalizes the second draw. This proves the description also at adaptive bounded stopping times. The algorithm's direction choices must not use the unobserved labels.

Coherences between different labels of the same total can survive the last twirl. We use the diagonal law only for estimates. The conditional mean absolute value over the remaining Haar isometry of the $A,A'$ term of $L_{\rm in}$ is at most $\sqrt{Z_A Z_{A'}}$, by positivity of $M$, Cauchy–Schwarz and the one-copy twirl on each diagonal. Project $M$ on the remaining modes to harmonic degree at most $d_0$ by (2) of [rectangular.md](rectangular.md) in every block, giving $M^\sharp$. Our estimator replaces $M$ with $M^\sharp$ in $T L_{\rm in}$. The same bound for each projected term costs an additional $m^{O_{d_0}(1)}$ at most by character convolution as in (3) there. Consequently records and labels of arbitrarily small inverse polynomial diagonal probability may be omitted in the error analysis. There are only polynomially many labels and $\int\sum_A Z_A=1$, so Cauchy–Schwarz bounds the cost of all terms with a bad label on at least one side by
\[
           m^{O_{d_0,l_{\max}}(1)}
                   \left(\int\sum_{A\ {\rm bad}}Z_A\right)^{1/2},\tag{4}
\]
where $l_{\max}$ bounds length. Include the tilt $T$ when also averaging planes. This permits taking zero score on exceptional records as well.

## 3. Choosing the directions

Designate some matched output columns as bases. Multiply all output columns by $\sqrt h$ in the function convention on sites with the normalized counting inner product. Use distinct formal monomials of charge one (one more ordinary than conjugated factor) in the bases, with weight the sum of integer weights including multiplicities. Conjugation preserves weight.

1. First match the top input Takagi mode to output $y$, the first base of weight one.
2. In increasing order $W=3,\ldots,L$, process all nonlinear charge-one monomials of weight $W$ in the bases. For each, orthogonalize its function off the output columns already matched, normalize and use as the next output column of weight $W$ (divide by $\sqrt h$ for unit ordinary norm). Reveal its input mate $x$.
3. Immediately choose the additional input space $Y$ of Section 5 of [compression.md](compression.md) from previous matches and $x$. Match an ordered basis of $Y$ from the input side. Add all output images as new bases, of weight $W-1$ each.

Fix a deterministic order within each weight and take zero score on a monomial residual norm less than $m^{-1}$ in normalized counting measure, with threshold conventions below. No new nonlinear monomial introduced in step $W$ has weight below $W+1$, since a new base of weight $W-1$ has to be accompanied by at least two other factors. Thus the lists are well defined with a finite bound depending only on $a_0$. Induct on the weights, bounding the number of monomials in finitely many variables, then use the finite bound in Section 5 of compression.md at each step of that finite list, which itself depends only on the number of preceding updates and $a_0$. Use a fallback for insufficient dimensions at small sizes.

Throughout weight $W$ the span assumption of Section 1 of [symbol.md](symbol.md) holds with this $W$. Every matched output column of weight $w$ is a combination of monomials of weight at most $w$ in the bases. For a monomial query this follows from orthogonalizing against columns of weight at most $w$. A new base is itself, even when its weight is smaller than the preceding query's. Conversely every processed monomial belongs to the span of columns of weight at most its own. Substitution gives the product property for all weights strictly below $W$. At the end it holds with $W=L+1$.

## 4. Bounds throughout the record

Under the diagonal law the following hold except with probability below any prescribed inverse polynomial, adjusting fixed constants.
* Every observed number of weight $w$ is at most $m\eta^w m^\nu$, and every matched output function has sup norm at most $m^\nu$. The slack can be as small as desired with $K\nu<b/10$ in symbol.md.
* Monomial norms before normalization are bounded below by a positive constant.
* At the end and immediately before each output query the remaining input obeys (5) of compression.md with a fixed polynomial cost and the Gaussian history there.

We may increase the fixed slack exponent during the bounded list. Start with $\nu_1>0$ so small that multiplying by $100(K+1)(L+2)$ once for every match or intervening estimate below still gives $K\nu<b/10$. For example allow $10(l_{\max}+1)$ multiplications with common upper bounds for $K,L$ in (2). Choose the moment orders after these exponents.

Initially $\ell=O(m\eta)$ and outside arbitrary inverse polynomial exceptions its mass is at least $m^{-C_0}$ (discard at most $n+1$ smaller masses). The conditional input is the normalized projection of $G_0$ in compression.md on total $R=n-\ell$. This number has at least inverse polynomial probability in $G_0$ because the normalizer in (3) of residual.md is at least $c m^{-1/2}$ and the weighting factor is at most one. This proves the initial Gaussian bound.

For each output query, (1) of symbol.md gives $v\le m\eta^W m^{(K+1)\nu}$ except with arbitrarily small inverse polynomial probability by factorial Markov of sufficiently high fixed order, since $m\eta^W$ grows as a power. Use this new slack in Sections 3–4 of compression.md. The input mate has law (8) there. The occupations of $Y$ drawn successively on the input side have the joint measurement law on $Y$ since the basis is fixed before revealing its images. Thus (14) there supplies the number bound of weight $W-1$, and (15) gives the next Gaussian bound. No Gaussian bound is needed during partial measurement of $Y$. The remaining number $R=n-O(m\eta m^\nu)$ and $R,B\asymp m$ throughout.

Two details justify the output induction.

**Base sup norms.** At each match from the input side with count $v$, the new output $z$ has density as in (8) of compression.md using $\mu_A$. For a normalized projected coordinate $e$ and each fixed $j$,
\[
                 \mathbb E(B|\langle e,z\rangle|^2)^j\le C_j.   \tag{5}
\]
First use a coherent number state $|w^R\rangle$ in place of $\mu_A$. As in Section 5 of [spectrum.md](spectrum.md), up to global phase $z=\sqrt T w+\sqrt{1-T}\,u$, $T$ beta with parameters $v+1,R-v+B-1$ and $u$ uniform on $w^\perp$. Expanding gives a polynomial of degree at most $j$ in $B|\langle e,w\rangle|^2$ with bounded coefficients uniformly in $v$ by sphere moments and $0\le T\le1$. For general $\mu_A$ replace the $i$th power by $B^i\operatorname{tr}\mu_A N_e^{\underline i}/R^{\underline i}$ by coherent symbols (coherent number projectors span the matrix space by polarization). The coordinate conclusion of (1) of symbol.md bounds these by constants. This includes width zero, or simply use the positive composition formula there. Apply union and Markov to give sup bounds with any prescribed small power, including for $y$ and each new image of $Y$. The symbol.md hypotheses for each image use only earlier columns.

**Gram bounds.** For all bases as functions, the Gram matrix of all distinct monomials in them and their conjugates through degree $L$ has minimum eigenvalue bounded below by a constant outside arbitrarily small inverse polynomial probability. Count each monomial once by its vector of exponents. Under uniform matching a base output can be drawn by projecting an independent standard complex Gaussian vector off the preceding matched space and normalizing in function norm. For any small fixed $\varepsilon>0$ this changes the vector by at most $\varepsilon$ in function norm except with probability $e^{-c_\varepsilon h}$: its squared norm concentrates and the removed squared norm uses at most a fixed number of exponential terms divided by $h$. This holds conditionally on the past. Supply the maximum number of independent Gaussian vectors in advance. For each possible prefix, multiply the empirical monomial Gram summands by a smooth cutoff between zero and one supported on a ball and equal to one on a smaller open ball. Under independent Gaussians the expectation is positive definite because no nonzero polynomial in the real and imaginary variables vanishes throughout that ball. The truncated entries concentrate to any small fixed tolerance with exceptional probability $e^{-ch}$ by the bounded-sum inequality. They are globally Lipschitz as functions of the row, so the changes above cost $O(\varepsilon)$ by Cauchy–Schwarz. Choose $\varepsilon$ sufficiently small and use the finite list of lengths. The full Gram dominates the truncated one.

Until a population bound has failed each tilt of a new mate relative to uniform costs at most $1/p_F^R(v)\le e^{C(1+v)}$ with $v=O(m\eta m^\nu)$. Thus the total comparison cost on population-bounded prefixes is $e^{o(m)}$, even allowing polynomially many labels. This proves the Gram lower bound at each needed prefix. In particular a queried monomial has distance bounded below from the span of earlier bases and monomials. The same bound gives sup norm at most $m^{(L+1)\nu}$ for each normalized monomial column if earlier bases have sup bound $m^\nu$: the Gram bound controls the coefficients of every unit vector in these monomials. This completes the induction, applying all estimates up to the first failure and using the Gram comparison on the prefix before a query.

## 5. Error on a terminal pair

Fix two retained labels $A,A'$ at a retained record with remaining counts $r,s$. Use $N=(r+s)/2,\ k=(r-s)/2,\ H_N=N(1+N/B)$. Let $\omega_J$ be the spin weights of the product of the **normalized** remaining input vectors. Write $p_J,p_J^\sharp,p_J^E$ for spin coefficients of the two-color trace in (2) of symbol.md and its versions with $M^\sharp$ and $E=M-M^\sharp$. They obey $p_J^E=p_J-p_J^\sharp$ by (5)–(6) of rectangular.md. Set
\[
         \mathcal R_J(p)=\frac{D_r(B)D_s(B)|p_J|}
                                       {d_{N,J}T_A T_{A'}} ,
\]
where $d_{N,J}$ is the spatial dimension after (4) of residual.md, including half-integer indices. By (5) of thirdstep.md, the conditional mean squared absolute error of this ordered pair over the last Haar isometry before multiplying by $T^2$ is bounded by
\[
                     Z_A Z_{A'}\sum_J\omega_J\mathcal R_J(p^E).  \tag{6}
\]
The same proof applies to any fixed number of matches: color exchange takes the product to the same spatial vector on the opposite magnetic line up to phase. Take the absolute trace after twirling. Zero masses contribute zero.

Take
\[
       t=b/10,\qquad J_c=m^t\sqrt{m/\eta},\qquad
             \delta=m^{2t}/\sqrt{m\eta},\qquad J_f=m^{1-50b}.
\]
Uniformly over retained pairs,
\[
 \begin{split}
   \mathcal R_J(p^E)
      &\le C_{d_0}m^{C_2-t(d_0+1)/2} &&(J\le J_c),\\
      &\le m^{O_{d_0}(1)}e^{-|k|}
             \exp[o(1)(\eta J^2/m+J^3/m^2)] &&(J_c<J\le J_f),    \tag{7}\\
   \mathcal R_J(p^\sharp)
      &\le m^{O_{d_0}(1)}\mathbf1_{\{|2k|\le d_0\}}
                                                    &&(\text{all }J).
 \end{split}
\]
Here $C_2$ depends only on the length bound. The last inequality follows by the block proof of (4) of rectangular.md with $\|M_{A'A}\|_1\le\sqrt{T_AT_{A'}}$. The projected block norm is at most $m^{O_{d_0}(1)}\sqrt{T_AT_{A'}/(D_r(B)D_s(B))}$ and the spin matrix unit has trace norm $d_{N,J}$.

For detail on the first two estimates, use (2) of symbol.md with $W=L+1$ and
\[
        A_1=m\eta^{L+1}m^{K\nu},\qquad A_2=m\eta^2m^{K\nu}.
\]
By (2), $A_1/\sqrt{m\eta}\le\sqrt\eta\,m^{K\nu}$ and $A_2/(m\eta)=\eta m^{K\nu}$. Thus $A_1\delta+A_2\delta^2+m\delta^3=o(1)$. Use the triangular Taylor argument (5) of rectangular.md on $|U|,|V|\le2\delta$ after dividing out $e^{rsUV/B}$. Each retained flat factor after division is uniformly bounded with value one at zero, since its quadratic coefficient shifts by $O_{d_0}(1)$ and $m\delta^4=o(1)$ by (7) there. Scale by $\delta$ and extract successive homogeneous terms by Cauchy. The coefficients are bounded for degree $a+b'\le d_0$ by
\[
          C_{d_0}m^{C_l}T_AT_{A'}e^{-|2k|}\delta^{-(a+b')}.
\]
The normalized residual vanishes through degree $d_0$, gaining the factor $C_{d_0}[(|U|+|V|)/\delta]^{d_0+1}$ on the half disk as in (12) of twoaxes.md. At angles through $O(m^{-10b})$ the bound (2) of symbol.md with extra polynomial factors depending on $d_0$ and changed quartic constant holds also for the retained part by (7) of rectangular.md. At larger unitary angles this part is exponentially small by the proof of (8) there, with the stated angular threshold and perturbation $O(m^{-50b})$. Its equal-radius cost $O(\log m+(r-s)^2/m)$ in log is absorbed by the loss of order $m^{1-20b}$ since $|r-s|=O(m\eta m^\nu)$. The unprojected trace has (3) of symbol.md. Both are still exponentially small with $e^{-|k|}$ extracted.

Invert by (9) of secondstep.md with $\lambda=2J/H_N$. Schur orthogonality on two copies of $SU(2)$ gives $(2J+1)^2e^{-\lambda J}$ in front of the supremum on matrices of singular values $e^{\pm\lambda/2}$. This includes half-integer spins by the same highest-line argument. At small off-diagonal angle $\omega$ in the unitary part of the polar decomposition factor out the two diagonals as in (13) of twoaxes.md. For matrix $T_{ij}$ their log modulus contribution is $-N\log|1-UV|+k\log|T_{11}/T_{22}|$, the latter term costing $o(1)|k|$. By the calculation there
\[
  \operatorname{Re}(UV)\le\lambda^2/4-\omega^2+
              O(\lambda^4+\lambda^2|\omega|+\lambda\omega^2+|\omega|^3).
\]
Thus $N+rs/B=H_N-k^2/B$ gives upper exponent
\[
       H_N\lambda^2/4-cm\omega^2-|k|+
          O(1+A_1\lambda+A_2\lambda^2+m\lambda^4)+o(m)\lambda^3 .
\]
Here $A_1^2/m=o(1)$, $m\lambda^2|\omega|$ is absorbed into the negative square and $O(m\lambda^4)$, and $|U|+|V|=O(|\omega|+\lambda)$. The dimension ratio costs at most $Cm\exp[J^2/H_N+O(1+J^4/m^3)]$ by Stirling and log concavity as there. This cancels the leading quadratic after inversion. For $J>J_c$ the remaining positive costs are $O(1)+o(\eta J^2/m+J^3/m^2)$ since $A_1/(\eta J_c)=o(1)$ and $A_2/(m\eta)=o(1)$. For $J\le J_c$ they are bounded. On $\omega\le m^{-t/2}\delta$ use the triangular residual bound with $\lambda=O(m^{-t}\delta)$. Beyond it use the negative square since $m^{1-t}\delta^2=m^{3t}/\eta$. This proves (7) with for instance $C_2=10(l_{\max}+1)+10$ using the prefactor of symbol.md.

The central contribution in (6) now has the first bound in (7) times $Z_A Z_{A'}$ by normalization. The intermediate contribution is superpolynomially small times $Z_A Z_{A'}$. For $|k|\le J/2$ use (6) of compression.md, which absorbs the exponent since $\eta J_c^2/m=m^{2t}$. For $|k|>J/2$ use the factor $e^{-|k|}$ and $\omega_J\le1$. The projected-only contribution at $J>J_f$ is negligible by the last estimate and (6) of compression.md. Polynomial factors on tail terms can depend on the exceptional powers in Section 4.

## 6. The unprojected far tail

At $J_f<J<c_0m$ apply the measurement inequality of (10) of thirdstep.md,
\[
                   |p_J|\le\sum_{|j'-J|\le n-N}p_M(j').
\]
It holds for the full matched space since the two colors there contain only $2(n-N)$ photons, permitting spin at most $n-N$. As there the off-diagonal unit is bounded by trace Cauchy–Schwarz against the positive two-copy measurement. We have $n-N=O(m\eta m^\nu)$ uniformly. By the dimension comparison of (13) there and the lower bound on $T_A,T_{A'}$ of symbol.md,
\[
             \mathcal R_J(p)\le
                 \exp[O(m\eta m^\nu\log m+J^4/m^3)] .
\]
In fact $D_r(B),D_s(B)\le D$ and the shifts of all factorial arguments are $O(1+m\eta m^\nu)$ compared with those using $n,h,j'$. The remaining flat ratio uses (16) of window.md. Since $J_f^3/m^2=m^{1-150b}\gg m\eta m^\nu\log m$ and $|k|\ll J_f$, (6) of compression.md absorbs this after choosing small enough $c_0$. Thus (6) for this part is superpolynomially small times $Z_A Z_{A'}$.

For $J\ge c_0m$ use the unnormalized pair estimate before dividing by the norms in (6). The input squared spin norm is bounded by $\sum_{|j-J|\le n-N}p_{\rm plane}(j)$ by the other half of (10) in thirdstep.md. This holds pointwise for the adaptive bases by the spin support inclusion. Include $T^2$ and integrate over untilted planes using (11) there. All shifted indices lie within $C m\eta m^\nu$ of $J$ independently of the plane. There are only polynomially many choices of $B,N,J$ and shifts, so we pay a polynomial times the maximum of
\[
               \frac{D^2}{d_{N,J}}\,
                  \frac{p_I(j)p_{F_h}(j)}{p_{F_m}(j)}p_M(j').
\]
As in (12) there the shifts cost at most $O(m\eta m^\nu\log m)$ in log in the flat dimension comparison. The strict rate gap of (13) of twocopy.md away from zero, including maximal spin, gives exponential decay. This is the step using the first integer sign certificate.

Take square roots in (6) and sum absolute errors over labels. On the main term this costs a polynomial independent of $d_0$ since $\sum_{A,A'}\sqrt{Z_A Z_{A'}}\le(n+1)^{l_{\max}}\sum_A Z_A$. Use Cauchy–Schwarz on the untilted measure separately for the macroscopic tail. For desired power $A_*>0$ choose
\[
                 t(d_0+1)/4>A_*+C_2+l_{\max}+20 .
\]
Then choose exceptional powers sufficiently large in (4), using only fixed Gaussian polynomial factors, moment orders and event constants in Section 4. Averaging over counts and masks with zero scores outside central counts proves
\[
           \mathbb E_U\sum_S|\widehat P_U(S)-P_U(S)|
                                  \le m^{-A_*}                    \tag{8}
\]
for large enough sizes. One can allow an extra power in the choices to cover rounding. No tests used just in the analysis are needed on actual inputs.


## 7. Implementing the estimator

A record is needed only for its final output subspace. All projections, contractions and harmonic truncations are basis independent within the matched space, since the projection on the complementary isometry is a character operation. Evaluate the resulting weight exactly as in Section 6 of thirdstep.md with $l$ matched modes. In detail use one top number marker and one matrix unit per mode. Differences on a single mode may have order $n$, with repeated equal derivatives implemented by Taylor extraction. There are at most $(2d_0+2l)^2$ distinct ordered direction pairs and a bounded number of additional Wick variables in (10)–(11) of rectangular.md. The factorial factors from the separate units multiply. Thus all formal polynomials have fixed numbers of variables, degrees $O(n+d_0)$ and polynomial bit bounds by the expansion after (11) there. Individual matched occupations are summed, with no assumptions about which labels are typical.

The construction of the subspace itself needs no stable computation of a full Takagi basis. In observed coordinates let $D_S$ be the complex symmetric pair matrix, and $K$ the real symmetric map $z\mapsto D_S\bar z/\sqrt{\lambda_1}$. On the orthogonal complement of the leading complex mode, the pushed-forward covariance $C_0$ of compression.md is
\[
                          (I+K)(I-K)^{-1}.
\]
In Takagi coordinates this is the one-mode formula in its Section 1. A passive basis change puts $x$ and $ix$ in its Section 5 at the newly selected output mode and its imaginary multiple, with every compression a known orthogonal projection in observed coordinates. Thus all operations to find the images of $Y$ can be carried out in these coordinates. They are exactly the images of the operations in input coordinates on the previously known directions and $x,ix$. In particular the conditional Haar argument has not used any future images in selecting $Y$. The leading mode's phase may be fixed from its revealed column, since the resulting labels differ only by number phases. All initial operations that use an arbitrary phase can use a column of the leading projector normalized by its length.

Here are precision details. Require a leading squared gap at least $m^{-2}$ with slack as in Section 5 of secondstep.md. Below cutoff take zero. This omits negligible true mass and permits polynomial accuracy costs for inverse gaps, including the displayed real inverse since $\|K\|$ on the remaining space is at most $1-c m^{-2}$ at retained gaps. One can invert on the full real space after zeroing the leading two quadratures. Compute the leading projection by the same inertia and adjugate method there. For a choice of its unit vector scan columns for a length above a threshold in $[1/(4\sqrt h),1/(2\sqrt h)]$. Use a threshold in $[m^{-1},2m^{-1}]$ for the monomial test, and those in compression.md for the coefficient vectors. Every one of these rules with an exact threshold in its range has the estimates proved above. A leading-gap cutoff in $[m^{-2},2m^{-2}]$ is equally admissible.

For an elementary implementation of the comparisons, draw independent thresholds on dyadic grids in their respective intervals, with relative mesh $O(2^{-m^5})$. Use rational subintervals of comparable length if needed. At every comparison the exact quantity being compared depends only on earlier choices. Thus conditional on those choices the probability of being within $2^{-m^5}$ of the new threshold is at most $m^{O(1)}2^{-m^5}$. This reasoning uses randomness only in stabilizing the tests, independent of the network. Outside these events the approximate branch agrees with the exact one if all intermediate errors are much smaller than $2^{-m^5}$. Every selected normalization has polynomial reciprocal, and there are boundedly many arithmetic and orthogonalization stages on vectors and matrices with polynomial norms, allowing fixed arbitrarily large powers in these norm bounds. The root and adjugate step can lose $O(m^2\log m)$ bits by the gap bound. Thus polynomially many bits suffice. Completing a frame may use the nearby-frame argument after (11) of rectangular.md, since the projection is invariant in the unselected coordinates.

For more detail on the absolute accuracy of the weight, on unit frames and $n\le m^2$, the exact sector likelihood including the tilt and projection is bounded by $2^{m^4}$ for sufficiently large $m$. Indeed the unprojected sector has at most the reciprocal of the reference probability of a feasible mask, at most $D_n(m)$, and character convolution costs a fixed polynomial. This also bounds zero-score branches. The derivative bounds for evaluation at any specified frame are $2^{\operatorname{poly}(m)}$ by the explicit truncated expansions of rectangular.md, including the reciprocal $G_{n/2}$ and all factorials of order at most $O(m^2+d_0)$. For example the coefficient operations can use trace-log series for determinants at constant term one. Each summand is obtained by products of polynomially many bounded input factors and factorials, with at most exponentially many in a polynomial such summands after expansion. The same bounds apply to intermediate truncated series and first derivatives by marking a factor. With the fixed number of variables, polynomially many guard bits thus give additive error $2^{-m^5}$ including frame errors, increasing the input precision accordingly. Clipping signed scores outside $[-2^{m^4},2^{m^4}]$ makes the cost on the rare threshold disagreements negligible as well. This proves (8) including independent evaluation randomness and finite polynomial precision.

Finally take $A_*=12$ and use the continuation path with $m^2$ stages and $m^2$ local steps per stage from Section 2 of [continuation.md](continuation.md). At its start use the critical sampler with vanishing mean error as in secondstep.md, and below the switch use the preceding estimates with their power slack. All bounds are uniform along the path by (1) and the formulas for $\beta_m$. Take positive parts of final weights, which does not increase their errors. The stationary one-step estimate proving (4) of continuation.md holds with fresh random weights by averaging the deterministic local inequality on each fiber of the auxiliary observation. The summed errors tend to zero, including polynomial-bit rounding of the local draws. As in that proof, vanishing Haar mean TV gives the fixed tolerances by Markov and a finite enumeration fallback by existence. This finishes (1).

The scale restriction in (1) enters in two distinct ways. Bounded depth suffices to project away the low-weight products, and the quadratic response of the remaining measurement is $o(\eta)$ per site. At parameters a fixed distance on the $\Delta>0$ side the proof supplies neither the fixed-depth error estimate nor a vanishing residual quadratic coefficient. For the fixed-parameter endpoint there, see [theorem.md](theorem.md).

