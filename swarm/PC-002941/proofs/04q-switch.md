# 4Q. Different answers for the very same positions

**Proved.** A single stationary ergodic stealthy law of positions can give exact transmission in the Lyapunov sense for finite-width layers and localization for point potentials **on the same open interval**, or the reverse. The point strength can even match the integrated layer strength at a prescribed central frequency. This is compatible with (4F.4), which compares leading terms at *zero* strength.

## Q1. Statement

Take any finite list of distinct models $(b,\sigma)$ as follows. The parameter $k_c>0$ is common to all.

* For $b=0$ take the point potential of strength $W=\sigma k_c^2$ at all frequencies, with $\sigma<1/2,\ \sigma\ne0$.
* For $0<b\le1/100$ take the dielectric layers with fixed $\lambda>-1,\ \lambda\ne0$, and put $\sigma=-b\lambda$.

Independently mark each model for either bounded transfer or localization. For all sufficiently small fixed $k_c>0$, there is **one** law on positions, with exact gap $K=1$, and an open interval containing $k_c$ in $(0,1/2)$, such that the following hold throughout the interval.

1. Every model marked for bounded transfer has the conclusions of H4, including purely absolutely continuous spectrum and a power bound below uniform in length and sample.
2. Every model marked for localization has positive Lyapunov exponent at **every** frequency, almost sure pure point spectrum with dense exponentially localized eigenfunctions, and exponential bounds on mean power, coherent amplitude and expected eigenfunction correlators as in (D1)–(D2).

The positions are specified by Q3. They use small iid inputs of size $h$, with the law fixed once one sufficiently small $h>0$ is chosen. Formula (4Q.6) gives the rate to leading order in $h$ for the second class. All sizes here can depend on the finite list. In particular, there is no claim that the common interval remains large as $k_c\downarrow0$. The same statement permits two different fixed contrasts on layers of **one given width**. No assumption on the signs relative to one another is needed.

We first record two technical details about applying the previous sections.

## Q2. Regularity and a reusable product estimate

### Derivatives of the controlled positions

For the smooth physical families of H2 and for the variations below, the rule in 4G with $Q$ normalized as in M1 has bounded partial derivatives through any fixed order in real input coordinates, at fixed construction parameters. The derivatives are continuous in the product topology, and for sites $l_1,\ldots,l_r$ differentiating the output at $j$ the bounds are
$$
                 C_{s,r}(1+\max_i|j-l_i|)^{-s}                 \tag{4Q.1}
$$
for every $s$, including any fixed number of frequency derivatives. Use the same statement when there are several controls and equations with invertible joint symbol, as in 7F below. The hypotheses for this detail are the smooth bounds on the raw transfers at given controls and inputs, including (4Q.1) for their derivatives, and the hypotheses of the control lemma. For the physical families here the raw bounds follow by differentiating the moment contraction, the analytic cell formulas and the smooth convolution operations, as in D1. At each fixed order the differentiated equation has the original contraction acting on its highest derivative, and all other terms are finite products of lower derivatives summed against rapidly decreasing kernels. In such products the bound with the maximum distance follows by putting a polynomial weight on any one path of summed indices from the observation to the chosen input, and using the summable bounds on the other paths. This proof also works when the inputs to the positions include a fixed smooth Fourier multiplier on sequences.

Here are details extending M1 beyond first derivatives. Its first derivative formula uses $P H$, its inverse, $X_\phi$ and the derivative of the transfer at **fixed controls**, with the outside $Q$ and angle factors. More explicitly take the limit of (4M.2) divided by the single input increment. The diagonal normalization gives the derivatives of $Q$ from those of its disk coordinate by the algebra at the end of M1. Then obtain the angle derivative by differentiating the diagonalization. In the formula for the first derivative, differentiate again using
$\partial L^{-1}=-L^{-1}(\partial L)L^{-1}$ for $L=P H$. At any step the needed derivatives of current entries and phases on the right are of order at most the already obtained one. Each differentiation of a phase product in (4G.4) inserts a sum of derivatives of phases along the intervening interval, or products of such sums. A fixed number of differentiations costs a polynomial in the interval length. For decay relative to a specified differentiating site, bound its distance to the output by its distance to the contributing site on that interval plus the interval length. Thus (4G.7), with extra integrations by parts and the previously obtained bounds, gives (4Q.1) for the kernels, including their output-input distance. The same reasoning applies to each projected output frequency of $X_\phi$, summing on the selected signs as in G2. The loss of a finite number of frequency derivatives is allowed by M1. Products and inverses therefore have the same bounds by summation, using the rapid inverse kernel of M1 for the undifferentiated factors. These differentiations are valid on the coordinate cubes: finite truncations of the differentiated sums have uniform tails at every fixed cell, and derivatives in a single fixed coordinate have small tails also in the output-site supremum by (4Q.1). For the inverse formula one can use the exact difference of two inverses with the same bounds. This proves the induction, and continuity by uniform tails. Alternatively, in differentiating observations in whole sequence directions, sum the single-coordinate derivatives. These sums converge absolutely by (4Q.1) and represent directional derivatives by changing the coordinates successively and estimating the tails. The next derivative bound gives uniform Taylor remainders. Use slightly enlarged cubes throughout.

### Product estimate

The following version of Sections 3–4D will be useful also in 4R. Use unit cells with a fixed number of separated points or layers, a fixed positive host margin at each cut and a continuous position rule in iid uniform scalar labels $A_j$ on a fixed interval. Allow slight symmetric enlargement and arbitrary fixed exterior as in D1. Use rapid sensitivity majorants for the positions as in Section 1, also for their first two derivatives. Use $p>0$ as physical derivative scale with $E=O(p^2)$, $p$ bounded above. Suppose a real determinant-one gauge $G_j$ in these scaled coordinates gives in the traveling basis
$$
   M'_j=
   \begin{pmatrix}e^{i\theta}&0\\0&e^{-i\theta}\end{pmatrix}
      \left(1+\varepsilon
        \begin{pmatrix}i g_j&b_j\\\bar b_j&-i g_j\end{pmatrix}
        +o(\varepsilon)\right),\qquad
     p\gtrsim\varepsilon^{1/3},\quad
     \min_{l=1,2}|1-e^{2il\theta}|\gtrsim p.                   \tag{4Q.2}
$$
Here $\varepsilon\downarrow0$ is the new fluctuation scale. Assume the following uniform conditions, also with a little slack in the energy ranges.

* The expansion through the remainder divided by $\varepsilon$ has the D1 locality bounds including derivative sums, derivative tails and rapidly small exterior changes of derivatives through order two. The remainder after division tends to zero also in first derivative sums. The gauges and inverses are bounded with rapid locality. Their label derivatives in these bounds are $o(\varepsilon^{1/3})$ through order two. Physical steps in the scaled basis have bounded norms and inverses also for partial cells, with first label derivatives bounded by a common rapid kernel of mass $o(1)$ for whole steps. Use smooth energy dependence locally in the real open energy range for the gauge and scale.
* Under simultaneous unit increase of the labels, $\dot g_j$ is bounded above by a strictly negative constant, and $\dot b_j$ is within a sufficiently small uniform error of a **common** bounded complex number. The error can be any fixed amount less than half the stated strict margin. One can reverse the direction of increase. Require $\mathcal S_{b}(2\theta)\ge c>0$, uniformly for the allowed common symmetric extensions of the label distribution. The coefficients may depend on the parameters.
* The physical model has the uniform one-cell bounds of Section 3.2 in unscaled coordinates, including position and energy derivatives. An energy window of radius $2\varepsilon^2$ has comparable $p,\varepsilon$ and keeps the above bounds for the crossing calculation on a slightly enlarged range. There is a constant label input giving a strict periodic passband on the range.

Then
$$
      \gamma(E)=\tfrac12\varepsilon^2
                        (\mathcal S_{b}(2\theta)+o(1)) .       \tag{4Q.3}
$$
The C1 conclusions on localization and (D1)–(D2) hold with $\varepsilon$ in place of $\epsilon$ and on the corresponding open range. For spectral type and correlations work at fixed physical parameters on compact subintervals, with scales bounded below there. For (D1) suppose also that the ratio $k/p$ is bounded below, as in the applications.

We detail the reductions to prevent confusion between the small parameters.

* In (4.4)–(4.5) the relative oscillation error for the common reflected derivative is $O(\varepsilon/p)$, while the variable error is covered by the strict margin. Thus the twist eigenvalue derivative in the simultaneous direction is at least $c p\varepsilon$, including the factor from the scaled energy form. Equations (4.6)–(4.8) use $(p\varepsilon)^{-1}$ instead of $W^{-2}$ with the same conclusion at height $\varepsilon^{12}$. For (4.9) normalize the mean by a constant conjugation of size $1+O(\varepsilon/p)$ as in Section 4.3, using the nonresonance bounds. The resulting centered off-diagonal differs from $b_j-\mathbb E b_j$ by $o(1)$. The estimates on the damped direction use only the physical cell bounds and rapid locality, so (4.10) gives (4Q.3).
* For (C5) the end gauge derivatives cost $o(1)$ relative to the main term using (C6) for $N\ge\varepsilon^{-1}$. In restricting to interior labels, the scaled raw derivative estimate needs a first moment tending to zero for the omitted kernel. This follows by combining its mass $o(1)$ with uniform rapid tails. Thus (C7) holds. The only modification for general rapid tails in C3–C4 is to take $\eta_N=N^{-20}, t_N=N^{-10}$. Spectral movement at distance $R$ is $O_s(R^{-s})$ for every $s$. In the concentration proof after (C10) use the kernel
$$
       C_s\min\{\log N,\,N^{20}(1+|j-i|)^{-s}\}.
$$
  Its mass is $O(N^{1/8}\log N)$ for sufficiently large fixed $s$ by splitting at $N^{1/8}$. The concentration exponent is at least $c N^{3/4}/(\log N)^2$ before a polynomial grid cost. In C4 the double-resonance error is now $O(R^{-7})$, still summable. Thus the proof of (C2), pure point spectrum and its population applies by C4–C5. For the stretched-exponential **averaged** statements we instead use the following stronger step.
* In D1–D3 all scaled derivative and locality hypotheses are as stated above. In (D5) the choice $L=\lceil\varepsilon^{-2/3}\rceil$ makes the relative oscillation error $O((\varepsilon+L^{-1})/p)=o(1)$. The end angle costs are $o(\varepsilon L)$ by the gauge hypothesis. In the second comparison of D3 replace $|W|$ in the bounds for end angles by the size of the gauge derivatives with rapid majorants, $o(\varepsilon^{1/3})$. For both applications below these derivatives are a fixed power strictly smaller in size than $\varepsilon^{1/3}$, in every needed majorant. This ensures (D10). The finite past change, moment comparison and the five-group argument in D4 are otherwise unchanged. In particular (D1)–(D2) follow even though the position tails here have only been bounded by arbitrary inverse powers.

This proves the product estimate.

## Q3. A single law for the list

Use (1.1)–(1.2) with $a=1/100$, and write $s=0.015$. The half-separations will be $s+Y_j$. For each model let $p^2=k^2-2W$, $\epsilon=W^2/p$, and denote the doubled Bloch angle of the unperturbed one-cell input $Y=0$ by $t=2\theta$. At $k=k_c$,
$$
 \begin{split}
 p&=k_c\sqrt{1-2\sigma},\qquad
 t=2p+\epsilon\,D_b(s)+O(k_c^4),\\
 D_b(s)&=(1-b+b^2)/3-2s+4s^2 .                               \tag{4Q.4}
 \end{split}
$$
Here and below the bounds apply separately to each member of the finite list. Indeed the periodic cell in (2.6) has diagonal coefficient $g(p)=D_b(s)/2+O(p)$ by (15.2); the gauge commutator costs $O(p)$. A determinant-one step within $O(\epsilon)$ of $R(p)$ has angle $p+\epsilon g+O(\epsilon |W|+\epsilon^2/p)$ for the expansion (2.6). For verification the argument of its upper diagonal entry is $p+\epsilon g+O(\epsilon |W|+\epsilon^2)$, and its modulus is $1+O(\epsilon^2)$ by determinant one. Use half the trace for the cosine, with sine comparable to $p$ since $\epsilon=O(p^3)$. The same estimates hold with a derivative in $s$, by the transfer expansion and implicit differentiation of the angle or of this comparison. In particular $\partial_s\theta/\epsilon\to -1+4s$.

The angles at $k_c$ are pairwise distinct for small $k_c$. Different $\sigma$ give different leading speeds. At equal $\sigma$ the correction distinguishes the widths since $D_b(s)$ is strictly decreasing on $[0,1/100]$. The angle increases locally with energy at fixed physical parameters by (B3). Thus each model has its own small open arc of $t$ in $(0,1)$, with all closures disjoint, corresponding to frequencies about $k_c$. In choosing such arcs and smaller subarcs we always keep the indicated value at $k_c$ in the interior. The finitely many resulting frequency intervals have a common open interval containing $k_c$.

Use (2.6) on **one** cell. Conjugate the zero-input step to $D(t)$ by a constant-in-space real change $S=1+O(\epsilon/p)$ as in H2. For a model indexed by $\nu$ write the resulting step as $\mathcal M_{\nu,j}$ in traveling coordinates. On its arc use the inverse function $k=k_\nu(t)$. Define the symbol
$$
   c_\nu(t)=e^{it/2}\sum_j e^{-ijt}
       \left.\partial_{Y_0}(\mathcal M_{\nu,j})_{12}\right|_{Y=0} .
                                                               \tag{4Q.5}
$$
These are the *total* derivatives with the gap correction recomputed. The sum converges with arbitrary derivatives by the smooth convolution bounds. At the central frequency $c_\nu(t)/\epsilon\to i(-1+4s)$ as $k_c\downarrow0$. In fact divide (2.6) by its fluctuation scale in taking the derivative. The upper derivative of (2.8) at $c=0$ gives exactly this single-site value in the limit. All remaining terms are $o(1)$ in absolute derivative sum by (2.5)–(2.7) and $S\to1$, with identical row and column sums at constant inputs. Hence all symbols are nonzero on sufficiently small closed arcs. The angular derivative $\partial_s\theta$ remains strictly negative there as well.

For each bounded-transfer model use its arc and negative copy in (4G.3), with $\rho=1$ and reflection by conjugacy. Complete a **single** auxiliary transfer around the circle, using the different physical formulas on their disjoint supports. Interpolate the nonvanishing symbol $b_{\rm e}$ as in G1 between the functions $c_\nu$ on these supports. Let $u(t)$ be a real even smooth circle function, zero on these supports and one on neighborhoods of zero and of the localization arcs and their negatives. Set
$$
       Y=u(D)\Xi+B,\qquad
                      \Xi_j=h A_j,\qquad
                A_j\ \text{iid uniform on }[-1,1] .
$$
The control $B$ is the one sequence in G1, with input $\Xi$. Off the supports the auxiliary upper response uses just $B$ as in (4G.3). All smoothness, spatial continuity and sequence derivative assumptions of G1 follow by H2 on these compact arcs, or the same proof at fixed $W$ using $p>0$ for points. The control symbol (4G.1) is exactly $b_{\rm e}$, since the derivative from $B$ to $Y$ is identity. This specifies the rule for $B$ for every sufficiently small $h$. If the list has no selected bounded-transfer models use $u=1,B=0$ directly. Take the origin uniform modulo **one**.

A useful feature is $B(0)=0$, $D B(0)=0$. The first follows by starting at the solution. To see the second, apply the linearized secant formula in M1. At the reference, the obstruction of the direct input derivative has symbol equal on each physical support to the cutoff times $c_\nu(t)u(t)$, and zero elsewhere, by G3. This vanishes by construction. The invertible control operator therefore gives zero derivative. By Q2 we have
$$
                  Y=h u(D)A+O(h^2)
$$
with uniform bounds of the indicated order on the derivative sums in $A$ and their rapid tails, also on a fixed slightly enlarged label interval. The law is exactly stealthy by Section 1. It is stationary ergodic after the origin shift and almost surely aperiodic by the mixing argument of I3, since the half-separations have a nonzero input derivative at zero and are recoverable from the points. For instance $u$ can be chosen between zero and one, so its zeroth Fourier coefficient is strictly positive. Restricting the inputs to a sublattice of sufficiently large spacing while holding the others fixed gives a map to the corresponding half-separations with derivative a strictly positive multiple of identity plus a perturbation of smaller norm after rescaling by $h$. This follows by summing the Fourier tails of $u$ and the $O(h^2)$ derivative bounds. Thus continuous independent parameters at positive density are visible in the positions. For the bounded-transfer class the asserted result now follows directly from (4G.2) and H4.

## Q4. The other models on this law

On a slightly smaller common frequency range the remaining models give
$$
        \boxed{\displaystyle
            \gamma_\nu(k^2)=\frac{h^2}{6}|c_\nu(t_\nu(k))|^2
                                      +o(h^2).}               \tag{4Q.6}
$$
The error is uniform on the range as $h\downarrow0$ at fixed small $k_c$.

Indeed use $\mathcal M_{\nu,j}$ of (4Q.5) at that model's own frequency parameter. It has the form (4Q.2) with $\varepsilon=h$, and $g_j,b_j$ from the derivative at the constant environment applied to $u(D)A$. The derivative of the imaginary diagonal coefficient under simultaneous increase of the normalized labels is $\partial_s\theta<0$, since $u(0)=1$. Here differentiation of the angle equals that of the diagonal phase in the **old** basis by simplicity of the diagonal eigenvalue. The reflected derivative in that direction is common as well. The spectrum of the linear response at $t$ is $|c_\nu(t)|^2/3$ by the iid variance and $u(t)=1$. The different choice of phases for the entry after removing $D(t)$ in (4Q.2) changes (4Q.5) by a factor of modulus one. A slight symmetric enlargement only increases the variance. The original constant law at zero inputs is in a strict passband on the compact interval. All changes and inverses are bounded there. Gauge derivatives and raw scaled transfer derivatives in the normalized labels are $O(h)$ with (4Q.1) by the proof above, also for the bounds on the normalized remainder in (4Q.2) by Taylor expansion. Thus Q2 applies. This proves (4Q.6) and all the claimed localization and averaged bounds. Although $h$ organizes the proof, any one choice below the resulting positive threshold gives the claimed statements at **fixed law and fixed contrasts**.

**Numerical.** [check_switch.py](../scripts/check_switch.py) checks the sign of the angular derivative, the matched-strength splitting in (4Q.4), the physical resonant symbol of (4Q.5) using the fixed Bloch basis in (B5), and the powers in the rapid-tail determinant estimate. The possible scalar change of off-diagonal phase from changing Bloch bases has modulus one: the two determinant-normalized bases for the same simple multiplier are related by a diagonal rotation. An additional position-dependent infinitesimal gauge contributes zero to the resonant sum by telescoping. The checks use both signs of $\sigma$. See [output](../data/check_switch.txt), including a splitting too small to resolve by direct double-precision subtraction at the smallest frequency. The computation tests the local inputs of the proof and does not approximate the entire infinite controlled law.
