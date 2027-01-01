# A transport rule on the closed admissible set

**Status: proof.** This supplement removes the diagonal choice of thresholds in [the admissibility theorem](admissibility.md) and extends sufficiency to transport. There is a single limiting prediction even when the coordinate collapses whole populations to the same point. A vanishing displacement in the dressing data lets the finite field realize it. A second version below uses the original rule exactly for bounded areal data, including equality in the Green inequality.

## 1. Statement

Let \(f_X(dz)\) be a measurable family of positive measures in \(\mathbb H\), supported in \(|X|\le R, |z|\le R\), of finite nonzero joint mass \(M\). The support can accumulate on the real line. Assume
\[
                     G f_X(z)\le\eta=\Im z
       \quad\text{for a.e. }X\text{ and all }z\in\mathbb H.            \tag{B1}
\]
Change the exceptional slices to zero. Write \(m(dz)=\int f_X(dz)dX,\ F_0(X)=\int_{-\infty}^X f_a\,da\). Thus \(K m\le 2R\) everywhere, and \(m\) has no atoms in \(\mathbb H\). Draw
\[
   (U,Z)\sim f_U(dZ)dU/M,\qquad
   Y=U-K[F_0(U)-m/2](Z).                                                 \tag{B2}
\]
This is still the centered preparation law. Potential evaluations are finite and measurable by positive integration. Write \(H_z\) for the conditional **probability** law of \(Y\) given \(Z=z\), using also \(H_z(y)\) for its right-continuous CDF. The normalization here differs from the cumulative in (3) of [proof.md](proof.md) by the spectral marginal.

**Prediction.** At every cut \((X,T)\) there is exactly one \(0\le F\le m\), as a measure, satisfying
\[
 h=X-K(F-m/2),\qquad
        H_z((h-vT)-)\le \frac{dF}{dm}(z)\le H_z(h-vT),\qquad v=-4\Re z .
                                                                         \tag{B3}
\]
The inequalities hold \(m\)-almost everywhere, and specify how to split ties. Then \(F(X,0)=F_0(X)\), the dependence on \(X,T\) is weakly continuous, and for each \(A<B\)
\[
   0\le\delta F=F(B,T)-F(A,T),\qquad
            0\le G\delta F(z)\le\eta(B-A)\qquad(z\in\mathbb H).         \tag{B4}
\]
This is a cumulative transport law. Where (3)–(4) of the main proof apply, it gives precisely that kinetic solution. We make no general differentiability or uniqueness assertion for a velocity PDE on singular data at equality.

**Finite launch.** Use \(L=N/M,\ b=\log N\), with the following prescriptions for large \(N\).

1. Draw (B2) conditional on \(\Im Z\ge 1/b\), retaining the original \(Y\) formula with the **unconditional** input law. Use a pole \(Z'=Z+N^{-4}V\), with \(V\) uniform on the unit disk. The conditioning is unnecessary if there is a fixed lower height. The disk displacement may be omitted for a spectrum with a fixed positive height gap and a polynomial ball bound as in (W1) of [wide.md](wide.md).
2. Take \(Y'=Y+b^{-1/2}W\) with \(W\) uniform on \([-1,1]\). Use \(Z',Y'\) in (2) of the main proof, including the independent annular variable. Use independent randomizations and \(N\) independent copies. There is no downstream calibration. A bounded continuous conditional jitter density with the same support and fixed bound, scaled by \(b^{-1/2}\), works too. Couple any two targets of equal \(m\) by sharing \(Z,V\) at each label. This includes equality of the actual finite eigenvalues with probability one. For small \(N\) if the height test would have zero mass one may reduce its threshold until it has positive mass, reducing the disk radius to less than half the threshold.

**Conclusion.** For every fixed \(A<B,T\) the measured cut zeros divided by \(L\) converge vaguely in probability to \(\delta F\); the intensity integral divided by \(L\) converges to \(4\int\eta\,d\delta F\). Here and throughout, the measured coefficient is the ordinary scalar one in the main proof. The log modulus divided by \(L\) converges in \(L^1_{\rm loc}(\mathbb H)\) to \(-G\delta F\), also in \(L^1\) on each specified interior circle. The conclusions hold almost surely on countable prescribed lists along any coupling across sizes. They persist under arbitrary receiver errors with \(L^1\) and \(L^2\) norms on the cell at most \(\exp(-b^6)\). The same precision suffices in full-line \(H^1\) at the transmitter for the specified bounded Euler time range, see §5. This is a sufficient accuracy bound. Convergence to general measurable data carries no universal rate. Shrinking-cell and fluctuation results in other supplements retain their own hypotheses.

Thus in the sense of [admissibility.md](admissibility.md), (B1) is an exact condition with an explicit launch, now also allowing spectral support approaching the real line. On each fixed cell the error \(\exp(-\sqrt N)\) in that equivalence is much smaller than allowed here. For necessity with arbitrary bounded support in the open half-plane use the same countable minorants there, exhausted away from the real axis. The zeroth spectral moment is tested vaguely, so no assertion of a total count including poles or artifacts escaping to height zero is involved.

## 2. Resolving ties by energy

More generally take any bounded joint law for \(Z,Y\) with marginal \(m/M\) as above and \(K m\) uniformly bounded. Minimize over measurable \(0\le u\le1\) the functional
\[
 \frac12\int (u-\tfrac12) G[(u-\tfrac12)m]\,dm
 +\int\eta\left[\int_0^{u(z)} H_z^{-1}(s)\,ds-(X-vT)u(z)\right]\,dm(z).
                                                                         \tag{B5}
\]
Use the lower quantile on \(0<s<1\), measurable by taking rational thresholds. The box is weakly compact in the real space \(L^2(m)\). The symmetric Green integral operator on this space is bounded by the row sum bound \(Gm\le C\) and Cauchy–Schwarz. Its quadratic form is strictly positive for nonzero bounded densities. Indeed first restrict away from the real axis and regularize by radially symmetric smooth probability densities supported in small disks. The Green energies converge by dominated convergence since a circular mean in either variable is at most the value at its center, and \(G\) is integrable for \(m\otimes m\). Use energy positivity from §1 of the main proof, then remove the restriction by dominated convergence. The same argument includes the addition of any signed smooth compact area density. Zero energy would imply, by Cauchy–Schwarz, zero pairing against \(-\Delta\phi/(2\pi)\) in this form for every \(\phi\in C_c^\infty(\mathbb H)\), hence \(\int u\phi\,dm=0\) for a zero-energy \(u\). This proves strictness on the box differences.

The second term is convex and Lipschitz there. Consequently (B5) is strictly convex and weakly lower semicontinuous by convexity and norm continuity on the closed box. There is a unique minimizer. Linearizing just the quadratic part shows that the minimizer must minimize the resulting separable functional. Indeed a strict decrease of the latter at another competitor gives a decrease along a short line segment by convexity and the quadratic remainder. Conversely such minimization suffices by positivity. Pointwise minimization is necessary and sufficient, by testing replacements on measurable sets with rational constants. The minimizers of \(\int_0^u H_z^{-1}(s)\,ds-yu\) in the box comprise exactly \([H_z(y-),H_z(y)]\), by the ordering of quantiles. This proves (B3) with \(F=u m\). Uniqueness and weak compactness, using the uniform continuity of the linear parameter term on the box, imply weak continuity in the parameters. Potentials at each fixed probe converge too, by truncating its \(L^1(m)\) kernel.

At zero time \(X\mapsto X-K[F_0(X)-m/2](z)\) is nondecreasing and 1-Lipschitz for every \(z\) by (B1). Thus all \(U\le X\) qualify for the upper inequality and every label with strict \(Y<h_0(X,Z)\) has \(U<X\). This proves (B3) for \(F_0\) and the initial condition. The values far enough to the left and right for bounded times are 0 and \(m\), since \(K m\), velocities and \(Y\) are bounded.

### Positivity in (B4)

For \(d=B-A>0\) set \(w=\eta d-G\delta F\). Then \(\Delta w=2\pi\delta F\). On \(\{w<0\}\) the graph rule implies \(\delta F\le0\), and on \(\{w>0\}\) it implies \(\delta F\ge0\). There is a small issue here because the potentials need not be continuous and their Laplacians can charge the zero set.

For these potentials the following distributional inequalities hold with the indicated **pointwise** sets:
\[
     \Delta w_-\ \ge-1_{\{w<0\}}\Delta w,\qquad
     \Delta w_+\ \ge 1_{\{w>0\}}\Delta w .                               \tag{B6}
\]
Here \(w_-=\max(-w,0)\). To verify them, first use any smooth convex \(\Phi\) with bounded derivative, mollify \(w\) radially with an even smooth probability mollifier \(\rho_\epsilon\) in the interior and apply the ordinary chain rule. At each interior \(y\), the mean absolute oscillation of \(w\) relative to \(w(y)\), averaged with this mollifier or its self-convolution centered at \(y\), tends to zero. Indeed for the kernel with source \(z\ne y\) this is pointwise continuity, and its mean absolute difference is bounded by \(2G(y,z)\) by superharmonicity in disks. Integrate against \(m\) using \(Gm(y)<\infty\). In the chain rule tested with \(\phi\ge0\), the right hand side after moving convolution onto the test is the integral against \(\Delta w\) of
\(\rho_\epsilon*(\phi\Phi'(\rho_\epsilon*w))\).
The just-proved averaged convergence at every point, boundedness on compacts and continuity of \(\Phi'\) give convergence to \(\phi\Phi'(w)\) against the signed measure. This proves \(\Delta\Phi(w)\ge\Phi'(w)\Delta w\). Approximate the positive part with derivatives zero on the nonpositive side and increasing to one over \((0,\epsilon)\), and apply the same argument to \(-w\). This proves (B6).

In particular \(w_-\) is subharmonic, with its pointwise values equal to its disk-average limits by the same oscillation proof. It vanishes continuously at the real line since \(Gm\le C\eta\), and is zero near infinity by \(Gm/\eta\to0\). The maximum principle gives \(w_-=0\). Now \(w=w_+\) in the other inequality, so \(\Delta w\) restricted to \(\{w=0\}\) is nonnegative. This proves (B4). In particular the transport preserves (B1) in the cell-average sense. The cumulative measures define a joint spatial measure by their monotone continuous increments. Its spatial marginal is absolutely continuous since for any compact spectral subregion the mass of an increment there is bounded by \(C d\) using (B4) at one exterior probe, and countable exhaustion suffices. Disintegration and the necessity argument of the admissibility proof also give (B1) for almost every downstream slice.


## 3. Opening a gap and removing the displacement

Let \(m_N/M\) be the law of \(Z'\) from §1. At fixed \(N\) use the graph problem (B3) with the joint law of \(Z',Y'\), and denote its output by \(F_N,h_N\). These are deterministic continuum quantities. By the circle mean bound,
\[
          K m_N\le C,\qquad \inf\Im Z'\ge 1/(2b),
\]
using that the conditioning probability tends to 1. The conditional CDF of \(Y'\) at each spectral point may be taken Lipschitz in its scalar argument with constant \(a=\sqrt b/2\), by independence of \(W\). For the bounded density option enlarge \(a\) by a constant. There are no graph ties. Set \(w=\eta(h_{N,B}-h_{N,A})\). Then
\[
     \Delta w=2\pi(p/\eta) w\,m_N,\qquad 0\le p\le a ,
\]
by taking the CDF secant and using (B4). In fact
\[
        h_{N,B}-h_{N,A}\ \ge\ (B-A)\exp(-a K m_N)
                         \ \ge\ (B-A)e^{-C\sqrt b}.                    \tag{B7}
\]
For a proof put \(P=K m_N\). The comparison function \(\psi=\eta e^{-aP}\) satisfies
\[
        \Delta\psi\ge 2\pi a e^{-aP} m_N .
\]
Indeed in the smooth case differentiating gives this right hand side plus \(a^2\eta e^{-aP}|\nabla P|^2\), using \(\Delta(\eta P)=-2\pi m_N\). The continuous potential at fixed \(N\) allows passage by spatial mollification on interior compacts, mollifying \(\eta P\) before division. Continuity follows by truncation of the logarithm using the bounded density of \(m_N\), or the stated polynomial ball bound if disk displacement is omitted. On any open set where \(w-d\psi<0\), the difference is superharmonic by these equations and \(p\le a\). It is zero on the real line and tends to zero at infinity by the far-field bounds for the potentials. The minimum principle proves (B7).

**Removing all regularizations.** At each fixed cut \(F_N\) converges weakly to \(F\). To see this, the joint laws of \(Z',Y'\) converge to that of \(Z,Y\) by bounded convergence and removal of an event of vanishing probability. Include the extra mark \(I_N=1_{\{Y'+v(Z')T<h_N(Z')\}}\) and take any subsequential weak limit of these laws. They are tight on the open half-plane times a bounded interval and a finite set. The selected spectral measures \(F_N\) then have a limit \(F_*\le m\).

We detail passage of the potential through this convergence. For two independent copies of the original labels the Green kernel \(G(Z_1,Z_2)\) is integrable, and almost surely finite. Under the two height tests, the kernels \(G(Z'_1,Z'_2)\) are uniformly integrable along the sequence. Indeed realize all the disk displacements on the original space, extending the kernel by zero if a height test fails. This nonnegative random variable converges almost surely to the original kernel. Its conditional average over the disks is bounded by the original by two applications of the Green circle mean, since both disks remain upstairs. Thus the integrals converge by Fatou and domination of the averages. Convergence in \(L^1\) follows by subtracting the pointwise minimum. Normalizing by the probabilities of passing the height tests does not affect uniform integrability.

Consequently in evaluating \(G F_N(Z')\) under the label laws the kernel can be truncated at a large constant with uniformly small mean error, by using an independent label with mark \(I_N\) for the source. This holds for \(Gm_N\) as well. For the bounded continuous truncated kernel, weak convergence of the source measures gives convergence uniformly for probe points in any fixed compact in the open half-plane. Use tightness of the sources and uniform continuity on compact products. The same truncation works in the limit by \(F_*\le m\). The probe laws are tight away from zero height up to arbitrarily small errors, so division by \(\eta\) gives joint convergence in law of the labels, the selection mark and the threshold, the latter to \(X-K(F_*-m/2)(Z)-v(Z)T\). The inequalities defining the two possible marks with ties allowed are closed in these variables. Thus the limit mark selects every strictly qualifying label, rejects every strictly disqualified one and splits ties according to some fraction. Its selected measure \(F_*\) solves (B3), proving \(F_*=F\) by uniqueness.

This also gives \(G F_N\to GF\) in \(L^1\) of probe area and of fixed interior circles. In fact the map from each source point to its kernel as an element of either \(L^1\) space is bounded and continuous, by truncation and the uniform \(L^2\) logarithm bounds in §6 of the main proof and the circle version in [fluctuations.md](fluctuations.md). Use tightness and approximation on compacts by a finite partition of unity. These arguments do not require a rate for the tail of the original spectral distribution.

## 4. Finite measurement with the regularized law

We give details of uniform estimates since applying a fixed-target theorem to a changing target would be insufficient. All probability estimates in this section can have failure \(O(N^{-P_0})\) for any fixed \(P_0>0\), by choosing constants. Take polynomially many bounded deterministic cuts and times as needed. Use \(z_i,Y_i\) now for the finite **primed** labels. With the stated probability all mutual distances exceed \(N^{-D}\) for a sufficiently large constant \(D\). This follows from the \(O(N^8)\) bound on the density after the disk displacement, or the alternative ball bound. For a fixed spectral probe in a bounded region include its separation too. The following two estimates hold:
\[
\begin{split}
   \max_i\Big|\sum_{j\ne i}G(z_i,z_j)1_{\{Y_j+v_jT<h_N(z_j)\}}
                   -L G F_N(z_i)\Big|&\le C\sqrt N\, b^2,\\
   \max_i\Big|\sum_{j\ne i}G(z_i,z_j)-L G m_N(z_i)\Big|&\le C\sqrt N\, b^2 .
\end{split}                                                             \tag{B8}
\]
The same holds for a deterministic probe with no omission. Truncate the kernel at \(C_D b\), using the separation event for the samples. The mean beyond the truncation per term is \(O(N^{-3})\) for sufficiently large \(C_D\), by integrating the polynomial ball bound times the log tail. Apply Hoeffding to the bounded terms, conditioning on the omitted point first. The omitted mean is bounded since \(K m_N\le C\) and heights are bounded. The estimate for \(\eta_i\) weights follows directly by boundedness.

Use the circle matrix and fractional minimizer of [short-windows.md](short-windows.md), §1, with radius \(r=N^{-2D-10}\). Write \(u^x\) for the minimizer at physical position \(x=LX\), with physical undressed marks \(y_i=L(Y_i+v_iT)\). Work in potential units, writing
\[
    H_i^x=\eta_i x-[G^r(u^x-\tfrac12)]_i,\quad
    \mu_i=H_i^x-\eta_i y_i,\qquad g_x(z)=G^r u^x(z).
\]
Here \(H_i^x\) includes the factor \(\eta_i\). A positive \(\mu_i\) requires \(u_i^x=1\), a negative one requires 0. The comparison (S2) in these units costs at most a constant times the maximum residual plus \(O(N^{-8})\), for the potential and for the coordinates in these units. Indeed at a positive difference of proposed and exact \(u_i\) the proposed coordinate must be at least the exact one, giving the upper bound on the potential there, and conversely. Use the disjoint circles and the maximum principle as in (S2). Variation across the circles is negligible since all inverse heights are \(O(b)\). Inequality (S3) also holds, in its original potential form. Apply the comparison with reference coordinates \(\eta_i L h_N(z_i)\) and the selected indicators of (B8), adding the self term at cost \(O(b)\). Thus at the separated probe
\[
             g_x(z)=L G F_N(z)+O(\sqrt N\, b^2).                       \tag{B9}
\]
The height sum \(\sum\eta_i u_i^x\) agrees with \(L\int\eta\,dF_N\) to this accuracy. For the difference from the reference indicators integrate their potential difference against \(-\Delta\phi/(2\pi)\) with \(\phi=\eta\) near all circles, cut off smoothly at infinity and zero on the real line, as in (W10). Use also height concentration.

### Few small margins

At a prescribed cut, for every fixed \(C_0\),
\[
                     \#\{i:|\mu_i|\le C_0 b\}=O(b^4).                 \tag{B10}
\]
Indeed deleting any \(k=\lceil b\rceil\) labels changes the potential by at most \(C k b\) even when evaluated at the deleted spectral points. Use the restricted minimizer as a trial and bound each removed circle by \(C b\), as in (S2). Given the rest and its own spectrum, the physical mark \(\eta_i y_i\) of each removed label has density at most \(C b^{3/2}/N\), by the independent displacement and height bound. It must lie within \(C b^2\) of the reduced coordinate to qualify. Before imposing separation these \(k\) necessary tests are independent given the rest. As in (S5), the expected number of qualifying \(k\)-sets on the separation event is at most \((C b^{7/2})^k/k!\). Dividing by \(\binom{\lceil C' b^4\rceil}{k}\) proves (B10).

Choose maximizing integer signs as in (L7) of [local-law.md](local-law.md), including the annular variables, and let \(\hat u_i=(1+s_i)/2\). The inequalities \(d_i(s)\ge0\) there give the same threshold conditions with residual \(O(b)\) in our units. Indeed
\[
 \frac12 s_i d_i(s)=\eta_i(x-y_i)-[G^r(\hat u-1/2)]_i
              +\tfrac12 s_i G^r_{ii}-\tfrac12\log|\zeta_i| .
\]
Thus by comparison
\[
        \|G^r(\hat u-u^x)\|_\infty\le C b,\qquad
                |\tfrac12s_i d_i(s)-\mu_i|\le C b .                     \tag{B11}
\]
This holds for any choice in an optimization tie. For any one deletion the same statements relative to the original fractional potential hold on the remaining labels, since removal changes it by \(O(b)\). In particular (B10) bounds the number with \(d_i\le C_1 b\) for each such optimization.

### From columns to the scalar

Here we use just the **finite** residue and quotient identities of [local-law.md](local-law.md), §§2,6, as in §2 of [propagation.md](propagation.md). For all probes in the upper half-plane separated by at least \(\rho=N^{-D-3}\) from the poles, the normalized matrix \(E=D_{\rm dress}\operatorname{diag}(1/B_+,1/B_-)\) has
\[
                     \|E\|+\|E^{-1}\|\le e^{C b^5}.                    \tag{B12}
\]
For detail, keep just the labels with \(d_i>C_1 b\) in (L3) with unchanged oriented residues. All denominators in the linear system are at least a fixed inverse power by separation and the height floor. The coefficients contain \(\exp(-d_i/2)\) from each square root. The forcing and operator norm of the summation part can therefore be made as small as any prescribed inverse power by the fixed \(C_1\), including after the evaluation factors \(1/\rho\) in (L8). This tail matrix is within \(1/2\) of identity. The quotient adds at most \(\exp(\sum_{\rm active}G(z,z_i))\) in norm, where the active labels have \(d_i\le C_1 b\), by the finite quotient factorization. There are \(O(b^4)\) by (B10),(B11), and each Green entry costs \(O(b)\). The inverse has the same norm by determinant one. The argument applies also to all the one-deletion problems at separated probes and at the omitted point. The coefficient of \(1/z\) at infinity of \(E\) costs \(O(b^4)\) since every active factor has bounded first coefficient and the tail has a small one. Thus (11),(B11) and the height comparison above give the cumulative intensity prediction with \(O(\sqrt N\,b^2)\) error.

The logs of the two column norms of \(D_{\rm dress}\) at the probe are now
\(-g_x(z)\) and \(-G^r\boldsymbol1(z)+g_x(z)\), up to \(O(b^5)\), by (B11),(B12). For their diagonal moduli the same bounds hold with the stated high probability. To see this, select the first label with \(|\mu_j|\le C_2 b\) for large \(C_2\) using only the raw locations and spectra, before annular randomization. If there is none, (B11) implies the entire \(E\) is a small tail, proving the claim. Otherwise in (20) of the main proof the two columns of the deleted matrix with its two input scalings at \(z_j\) have log norm ratio \(2\mu_j+O(b^5)=O(b^5)\) by (B11),(B12) including the omitted-point comparison. Their determinant divided by their norm product has modulus at least \(\exp(-C b^5)\). The conditioning cost is thus \(\exp(C b^5)\). The factor \(|\beta_j(z)-1|\) in the proof of (20) is at least \(c/b\) for probes in the compact. The two-real-variable polynomial estimate there, with threshold \(\exp(-b^5)\) relative to the guaranteed coefficient size, proves the scalar assertion by conditioning on all other annular variables. The deleted estimates used here hold for every choice of these remaining variables on the location event.

### Reading a cell

In (12) of the main proof the first term has log modulus \(-(g_{LB}-g_{LA})+O(b^5)\). The second has upper bound \(-2\eta\ell+(g_{LB}-g_{LA})+O(b^5)\) in the log. By (B7),(B9), the nominal gap \(2\eta\ell e^{-C\sqrt b}\) dominates the errors for fixed \(A<B\). Thus
\[
  \log|a_{AB}|=-(g_{LB}-g_{LA})+O(b^5)
               =-L G(F_{N,B}-F_{N,A})+O(\sqrt N\, b^2).                \tag{B13}
\]
These are probability estimates at any deterministic probe on the compact. As before Fubini and Markov make the exceptional area and angular measures as small as any fixed inverse power with the required probability. The entire-function and disk arguments of §6 of the main proof and the circle version in [fluctuations.md](fluctuations.md) then give the last estimate in integrated form. Use (B4) for the deterministic target bound. By §3 we obtain the asserted limits and spectral conclusion from the distributional Laplacian. The exceptional probabilities are summable and the deterministic limits require no common random sampling across \(N\).

The proof of §5 of [short-windows.md](short-windows.md) applies with \(b^5\) replacing \(b^4\). Indeed on a unit mesh the column bounds just proved and (S3) give \(\log\|T(c,d)\|\le-(g_d-g_c)+C b^5\) for the normalized matrix, while (B13) gives the scalar lower bound in the same potential units. For any field error of \(L^1\) norm \(\epsilon\) the relative change is therefore at most
\[
           e^{C b^5}\big(\exp(\epsilon e^{C b^5})-1\big)
\]
off the common small exceptional set. Even \(\epsilon=\exp(-b^6/2)\) suffices. The integrated bounds again use the same disk argument, and intensity uses Cauchy–Schwarz.


## 5. Precision through propagation for the regularized law

Here are the adjustments to [propagation.md](propagation.md), which uses exact identities for arbitrary simple poles. They justify the transmitter statement and give, if desired, a finite list of \(O(N b^{10})\) complex samples, each with \(O(b^6)\) bits per quadrature, and interpolation bandwidth \(O(b^{10})\).

* On the unit grid of space and time in §2 there, use (B10)–(B12). Throughout a unit grid cell retain its signs, increasing the margin cutoff by a fixed amount. This is sufficient since the raw log slopes are bounded. The quotient argument applies on the entire grid cell. At \(|x|\ge C_*N\) and \(|t|\le T_*L\) choose all signs equal to \(\operatorname{sgn}x\). Indeed \(\sum_{j\ne i}G_{ij}\le C\eta_i N+C\sqrt N b^2\) by (B8), \(Y'\) and \(v\) are bounded and \(\eta_i\ge 1/(2b)\). Thus for large \(C_*\), \(d_i\ge c|x|/b\). Tail estimates gain \(\exp(-c'|x|/b)\), sufficient also after any fixed polynomial factors in \(|x|,N,b\).
* In the Laurent estimate take the circle of radius \(C_3 b^4\) in place of \(C_3 b\). The \(O(b^4)\) active factors each have norm at most \(1+C_4/|z|\) there, and the tail remains within \(1/2\) of identity by the same absolute bounds downstairs. This proves (T2) with \(H=C_5 b^4\), using exactly the derivative induction there.
* On circles at distance \(\rho\) from the poles use (B12). In §3 there, a polynomial multiplying each of the bounds for \(|a_j|,|l_j|\) can now be \(\exp(C b^5)\). The determinant identity cancels the same factors as before. The one-sided kernels controlling off-diagonals have \(L^1\) norms at most \(b\). Thus (T3) and the bounds on the two discrete projections in (T5) cost \(\exp(C' b^5)\). The real-frequency estimate (T7) is still polynomial, since a fixed number of derivatives of unitary factors costs only additional powers of the reciprocal minimum height. The product of the input and output bounds summed over the poles in (T6) is at most \(\exp(C'' b^5)\). This proves the same bound on the linearized operator. The nonlinear bootstrap in §5 there has prefactor \(\exp(C''' b^5)\), giving \(H^1\) solution error at most \(\exp(-3 b^6/4)\) for large \(N\) at the specified initial error. The conversion on a cell costs at most \(O(\sqrt N)\). This proves the transmitter assertion.
* In (T8) take derivative order \(\lceil c_1 b^6\rceil\), bandwidth parameter \(c_2 b^{10}\) with \(c_1\) then \(c_2\) large. The factor \(4m H/K\) in that proof, with \(m\) there denoting derivative order, stays below \(1/4\). Fourier tail, aliasing and truncation errors thus fall below \(\exp(-2 b^6)\). The sample values are bounded by \(2H\) and the interpolation norm is polynomial, giving the stated rounding requirement.

These are sufficient bounds from exact transmission. No hardware interpretation of the powers in this boundary result is proposed.

## 6. Bounded areal targets require no added displacement

**Proved alternative.** Suppose \(f_X(dz)=f_0(X,z)dA(z)\) with \(f_0\) bounded and measurable, retaining (B1) and bounded support, possibly touching the real axis. Then the conclusions about measured spectra and intensity at fixed macroscopic cells hold for the **original** law (B2), with no height restriction, spectral displacement or \(W\) displacement, and even with independent uniform phases alone. For this alternative we assert receiver stability for errors at most \(\exp(-\sqrt N\,\log^2 N)\) in \(L^1,L^2\). The improved precision assertions of §§4–5 required the regularized rule. The smooth strictly subcritical class has the stronger results proved separately.

First, for almost every spectral point, pushing \(f_0(X,z)dX\) through the monotone map in (B2) creates no atom. At each admissible \(X\), \(u=\eta-G f_X\ge0\) has \(\Delta u=2\pi f_0(X,\cdot)\) and locally square integrable second weak derivatives in the open half-plane. To see the regularity, \(u\) and its gradient are locally bounded by the integrable logarithm and inverse-distance bounds. Multiply by an interior smooth cutoff. Its Laplacian is square integrable, so all second derivatives are square integrable by Plancherel. A Sobolev function with one square-integrable derivative in each direction has gradient zero almost everywhere on any fixed level set. Indeed restrict to almost every coordinate line, using the absolutely continuous representative there, and take difference quotients at differentiability points that accumulate other points of the level set. This gives the claim by Fubini. Apply it to \(u\), then to each first derivative on its zero set. Thus \(f_0=0\) almost everywhere on \(\{u=0\}\) at that \(X\). Now apply Fubini in \(X,z\). The derivative in \(X\) of the map (B2) is \(u/\eta\) almost everywhere. For almost every \(z\) the density therefore vanishes almost everywhere on every interval where the map is constant. The only other fibers are points or empty, proving the assertion. In (B3) there are no atoms to split at any time. In particular
\[
                 \delta F\big(\{h_B=h_A\}\big)=0 .                     \tag{B14}
\]

Use [wide.md](wide.md), §1 with the improved error \(E=\sqrt N\log N\) of §5 there. The bounded marginal satisfies (W1), and (W2) holds with the ordinary threshold selection at each cut by (B3). Condition (W3) is (B4). We have the asserted intensity estimate. The column bounds are valid at every cut of an \(O(N)\) deterministic unit mesh with the polynomially small failure probability there, at each fixed probe, and (12) gives the log **upper** bound
\[
              \log|a_{AB}(z)|\le -L G\delta F(z)+C E                    \tag{B15}
\]
by (B4), without needing a strict gap. On each compact subset of the open strict set \(\{h_B>h_A\}\), (W4) holds since the potentials are continuous, and the matching lower bound holds off the small probe exception set in that proof. The strict set contains an open disk high in the half-plane by the far-field estimate. Under the stated receiver error (B15) and the strict-set lower bound persist. Indeed the normalized matrix log bound on mesh subintervals is \(-L G(F_d-F_c)+C E\) by the column estimates and (B4), now writing \(F_c\) at the corresponding macroscopic cut. All missing mesh lengths in the ordered perturbation estimate cost at most \(\eta\) times their total length in this exponent, by (B4). The absolute change is thus bounded by \(e^{-LG\delta F+CE}(\exp(\epsilon e^{CE})-1)\) off the exceptional set. This proves the claim, with the same probability and integrated control as in §4 above.

Here is why this suffices even if the contact set has interior. Almost surely, take the Fubini and disk-log bounds on a countable exhaustion of the half-plane and of the strict set. They hold eventually on each compact of the exhaustion and uniformly for all the allowed errors. For any sequence of these fields, \(L^{-1}\log|a_{AB}|\) is precompact in \(L^1\) on compacts and on prescribed fixed interior circles. One direct proof uses the disk decomposition in §6 of [proof.md](proof.md). Choose a good center in the auxiliary disk, and radii sufficiently large to contain the desired compact well inside the inner disk. The harmonic parts divided by \(L\) are uniformly bounded on a larger neighborhood, hence precompact by interior harmonic estimates. The removed zeros counted with weight \(1/L\) have bounded total mass on a common compact. Pass to subsequences of the centers, radii and zero measures. Each log Blaschke factor, as a function on the smaller compact or circle, depends continuously in \(L^1\) on zero location, radius and center, by the uniform \(L^2\) logarithm bound and truncation. The nonsingular denominator stays away from zero. Thus these integrated sums too are precompact, using finite partitions of unity as in §3. The limiting decomposition gives the same log potential and harmonic function in area and on the circle. Its subharmonic representative is given pointwise by the decomposition, since the disk means of log potentials tend to their values by monotonicity for the singular logarithm and continuity for the rest.

Any subsequential area limit \(v_*\) is subharmonic. By (B15) and the strict-set lower bound,
\[
              v_*\le -G\delta F,\qquad v_*=-G\delta F
                  \ \text{on }\{h_B>h_A\}.
\]
These inequalities first hold almost everywhere and then for the subharmonic representative by disk means and continuity of \(G\delta F\). Now \(\Delta v_*\) is a positive measure. On the strict open set it equals \(2\pi\delta F\), which by (B14) accounts for **all** of \(\delta F\). Thus \(\Delta v_*\ge2\pi\delta F\) everywhere. The function \(v_*+G\delta F\) is subharmonic, nonpositive and zero on an open disk. The strong maximum principle makes it identically zero. This identifies every limit including the restrictions on the circles, proves the integrated assertions and completes the alternative. This reasoning uses absence of mass on contact. For general singular spectra §3 opens a quantitative gap in the finite prediction instead.

