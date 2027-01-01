# Exact discrete data from a finite list of analog commands

**Status. Proof.** There is a difference between prescribing the poles of an ideal multisoliton and prescribing the poles of the actual interpolant of a finite list. We can impose **all** the prescribed poles and the left/right proportionality constants exactly on the latter, using a small, convergent correction at launch. This result concerns ideal real-valued controls with no quantization. Polynomial accuracy after rounding is also possible. The numerical device tests in [optics.md](optics.md) use uncorrected fields or separately specified modifications and have their own tolerances.

We use two facts about this ensemble. Along the real spatial axis the maximum channel weights distribute the very small modulus of the full Blaschke product among **successive propagators** with a common normalization. In a direct spectral calculation the smallness then cancels. For each pole there is also a spatial cut where the two Jost columns have matching scales after multiplication by the free exponentials and the norming factor. At this cut a ratio at the actual perturbed eigenvalue is stable. Computing the ratio at a prescribed end using an independently perturbed spectral argument can instead incur exponential amplification [Gelash and Mullyadzhanov, (15)–(19)](https://arxiv.org/pdf/1912.00203v1#page=4).

[Shepelsky et al., Theorem 2.6](https://arxiv.org/pdf/1907.01331#page=12) give exact time-limited signals starting with an entire scattering coefficient \(b(z)\) of specified Fourier support and selecting compatible zeros of \(1-b^* b\). Here the inputs are extensive **discrete** data fixed in advance. We also provide length-dependent conditioning and approximation bounds for the spatially prescribed gas. The continuous data are free to change.

## 1. Statements

Fix the ensemble and conventions of [proof.md](proof.md), and fix \(P_0>0\). With probability \(1-O(N^{-P_0})\) there are the following bounds, with deterministic exponents. They hold for a fixed finite number of jointly designed profiles by a union bound. A polynomial bound below means \(C N^C\), with constants allowed to change. The statements are for sufficiently large \(N\).

* Write \(q\) for the exact reflectionless launch, and take the full-line direct problem on \(q+e\), \(e\in L^1(\mathbb R)\). For some \(A,C\), if \(\|e\|_1\le N^{-A}\), the perturbed field has exactly \(N\) upper-half-plane eigenvalues, simple and unambiguously matched, and no real zero of transmission. Its discrete data satisfy
\[
  \max_j\left(|\widetilde z_j-z_j|+
            |\log(\widetilde b_j/b_j)|\right)
                              \le N^C\|e\|_1 .                        \tag{F1}
\]
Here \(-\widetilde b_j\) is the proportionality of the decaying left and right Jost solutions at the new eigenvalue. The log branch is near zero. The same relative-log estimate holds for \(-\widetilde b_j/\widetilde a'(\widetilde z_j)\) relative to \(-b_j/B'(z_j)\). The map in local coordinates has polynomial first and second derivative bounds. At the reflectionless data there is a right inverse given by reflectionless synthesis, also with polynomial bounds in the local coordinates.
* For any fixed \(p>0\), use \(O(N\log^2 N)\) complex sample values, the fixed interpolation (T8) in [propagation.md](propagation.md) with a smooth taper, and optionally a fixed smooth gate. The interpreted waveform \(q_{\rm cmd}\) can have **exactly** \((z_j,b_j)_{j=1}^N\) as its discrete data, no extra eigenvalues, and
\[
        \|q_{\rm cmd}-q\|_1+\|q_{\rm cmd}-q\|_{H^1}\le N^{-p}.        \tag{F2}
\]
Without gating it is band limited to \(O(\log^2 N)\) in angular frequency. With gating it has duration \(O(N)\) and the given band limit applies before gating. Use a separate correction for either choice. The pulse can have a small continuous spectrum. In particular the two finite commands for an isospectral pair have the same exact global eigenvalues. We prescribe the \(b_j\) convention in (2) of the launch rule. We do not simultaneously prescribe \(a'(z_j)\).
* The correction is obtained by iterating direct and inverse scattering on the launch alone with an error contraction factor at most \(1/2\). The exact statement uses the limit, and the number of iterations for any fixed inverse-power tolerance is \(O(\log N)\) in exact arithmetic. With sufficiently fine \(O(\log N)\)-bit rounding of the final commands one can preserve (F2) and achieve any fixed inverse-power tolerance in (F1). Choosing \(p\) large enough invokes the same-realization propagation and measurement estimates of [propagation.md](propagation.md). In particular the finite commands can realize the limiting null test, with convergence of the two measured contrasts and with the common eigenvalues imposed before rounding. There is no requirement to differentiate the trajectory through a downstream measurement.

The bounds are asymptotic with potentially large exponents. A topology on the inputs is important here. An absolute error in the exponentially small scalar transmission at an arbitrary complex argument is not the \(L^1\) error of a physical field.

## 2. Direct estimates for a field perturbation

Use the events of §2 of [propagation.md](propagation.md), in particular separation \(N^{-b}\), \(\max_j\sum_{i\ne j}G_{ij}=O(N)\), (T1) and the tail bounds. Increase \(b\) if needed. Set \(\rho=N^{-b-3}\) and work first at probes of height \(\eta\ge0\) outside the open disks \(|z-z_i|<\rho\). Use maximizing signs at each location \(x\), breaking ties arbitrarily, and put
\[
           g_x(z)=\sum_{s_i(x)=+1}G(z,z_i),\qquad
           g_\infty(z)=\sum_i G(z,z_i).
\]
The signs are all negative sufficiently far left and positive sufficiently far right. Uniformly in this probe region and in all real \(x\le y\),
\[
 \begin{split}
  -C\log N&\le g_y-g_x\le\eta(y-x)+C\log N,\\
  \|T(x,y;z)\|&\le N^C\exp(g_x-g_y),                                  \tag{F3}
 \end{split}
\]
where \(T=e^{iz(y-x)}S\) and \(S\) is the spatial transfer of \(q\).

Here are details to check the uniformity. The maximum principle proof of (P4) of [readout.md](readout.md) works deterministically for these pairs. At a positive change the sum of changed charges times \(G\), excluding self, is at most \(\eta_i(y-x)\), and at a negative change it is at least that amount. Smear at a radius \(r\le N^{-2b-10}\) to absorb the self logarithm at the cost of \(O(\log N)\), using \(r=N^{-2b-10}\) for \(|x|,|y|\le C_*N\). In this range the barrier varies by \(O(Nr)\) on each circle. Beyond these bounds clamp both points to \([-C_*N,C_*N]\), where the extreme signs have already been reached, which can only reduce the required upper barrier. The simultaneous estimate for the normalized dressing \(E\) in §2 of the propagation proof used signs from a grid at spacing at most one. Changing from the nearest grid point to the maximizing signs at \(x\) preserves the polynomial estimate. Indeed at this fixed \(x\) the margins of the old signs are at least \(-O(1)\). The comparison (C2) of [synthesis.md](synthesis.md) bounds the change of \(g_x\) by \(O(\log N)\) everywhere outside the probe disks, with no factor proportional to the probe height. Thus each column of \(D\) is bounded by a polynomial times \(e^{-g_x}\) or \(e^{-(g_\infty-g_x)}\), respectively. The representation of \(T\) by \(D(y)\operatorname{diag}(1,e^{2iz(y-x)})D(x)^{-1}\) gives (F3), since the two rank-one bounds have exponents \(g_x-g_y\) and \(-2\eta(y-x)+g_y-g_x\).

Allow arbitrary complex off-diagonal perturbations of the spatial generator with integrated matrix norm \(\epsilon\). This complexifies the two real components of a physical perturbation, at constant cost in their norm. The direct problem with these independent entries is holomorphic in them, by the ordered series. For the normalized transfer on \([x,y]\), each term with \(m\ge1\) insertions has norm at most
\[
           e^{g_x-g_y} N^{C(m+1)}\,\epsilon^m/m!,
\]
by telescoping (F3) over **all** intervening intervals. Therefore for \(\epsilon\le N^{-C-1}\) the difference costs at most \(N^{C'}\epsilon e^{g_x-g_y}\). Passing to the two half-line solutions and the full-line scalar gives
\[
 \begin{split}
     |\widetilde a-B| &\le N^{C'}\epsilon |B|,\\
     \|\widetilde l(x)-l(x)\| &\le N^{C'}\epsilon e^{-g_x},\\
     \|\widetilde r(x)-r(x)\| &\le N^{C'}\epsilon e^{-(g_\infty-g_x)} .
 \end{split}                                                           \tag{F4}
\]
The normalized \(l,r\) use [transfer.md](transfer.md) conventions, and equal \(D e_1,D e_2\) at the ideal launch. The right column uses the adjugate of \(T(x,y)\), linear in its entries. The limits and spectral analyticity in the open half-plane follow by iterated integration against integrable coefficients and free normalized propagators of norm at most one. This also justifies holomorphy on the complexified \(L^1\) neighborhood. In a physical perturbation \(\epsilon=\|e\|_1\).

Take the exponent in the perturbation threshold sufficiently large. The first inequality excludes any zeros off the disks and Rouché's theorem gives exactly one simple zero per disk. For the \(j\)-th disk put \(D_j^0=\exp(-\sum_{i\ne j}G_{ji})\). All other Blaschke factors there have product modulus within a factor two of \(D_j^0\), by logarithmic differentiation and separation since \(N^{1+b}\rho=o(1)\). On the disk,
\[
    |B(z)|\asymp D_j^0|z-z_j|,\qquad
    |\widetilde a(z)-B(z)|\le N^{C'}\epsilon D_j^0 \rho
\]
by the maximum principle, allowing a constant factor. Thus the root displacement is bounded by \(N^{C''}\epsilon \rho\). By Cauchy estimates on the half disk and \( |B'(z_j)|\asymp D_j^0\), the relative change of the derivative at the respective roots is bounded by \(N^{C'''}\epsilon\). Simplicity and uniqueness also give holomorphic dependence of the roots, for instance by a contour integral.


## 3. Stable norming data at a matching cut

For each \(j\), choose a cut \(x\) on the unit grid where
\[
 \left|2\eta_j x-\log|b_j|-g_1^{(j)}+g_2^{(j)}\right|\le C\log N ,
 \qquad g_a^{(j)}=\sum_{i\ne j,\ {\rm channel}\ a}G(z_j,z_i) ,         \tag{F5}
\]
with channels at \(x\). Indeed \(j\) must change sign between some consecutive grid points within \([-C_*N,C_*N]\). Compare the two sign choices at the same point, where both have margins bounded below by a negative constant. By (C2) of the synthesis proof the bracket at \(j\) changes by \(O(\log N)\) in this comparison, and its signs must be opposite up to the constant tolerance. This proves (F5). No monotonicity of signs is used.

Write \(d_a=e^{-g_a^{(j)}}\), so \(d_1 d_2=D_j^0\). On the disk of \(j\), the ideal columns have norms bounded by \(N^C d_a\) and the differences from (F4) by \(N^C\epsilon d_a\). Apply the boundary estimates followed by the maximum principle. The factor belonging to \(j\) itself can simply be bounded by 1. At the central point both ideal columns also obey the lower bounds \(N^{-C}d_a\). To check, the determinant is \(B\), and Cauchy bounds the column derivatives by \(N^C d_a\) after increasing \(C\). Since \(|B'(z_j)|\asymp d_1 d_2\), at least one column has this lower bound. The proportionality
\[
     l(x,z_j)=-b_j e^{2iz_j x} r(x,z_j)
\]
and (F5) make the two norms divided by \(d_a\) comparable up to a polynomial. Choose a common component with the resulting lower bounds for both, possible by the same proportionality.

Evaluating the two perturbed columns at the new root changes this component by at most \(N^C\epsilon d_a\), using the displacement and Cauchy estimates above. Their determinant vanishes there. Consequently
\[
  \widetilde b_j=-e^{-2i\widetilde z_j x}
        \frac{\widetilde l_k(x,\widetilde z_j)}
             {\widetilde r_k(x,\widetilde z_j)}
\]
has relative error at most \(N^C\epsilon\), including the exponential since \(|x|=O(N)\). The component \(k\) can depend on \(j\). This argument also holds for complexified perturbations. Shrink the inverse-power ball so the log near one is holomorphic with modulus bounded by 1. Thus the map
\[
 {\cal D}(q+e)=
    \big(\widetilde z_j-z_j,\log(\widetilde b_j/b_j)\big)_{j=1}^N
\]
in the max norm has polynomial first and second derivative bounds on half the ball by the one-variable Cauchy estimates on lines and polarization. This proves all the direct claims including (F1).

## 4. Moving the input labels

Let \(\theta=(w_j,p_j)_{j=1}^N\) have complex coordinates treated as real pairs, with max norm, and let \(Q(\theta)\) be the reflectionless launch with poles \(z_j+w_j\) and normings \(b_j e^{p_j}\). In a ball \(\|\theta\|\le N^{-A_1}\) of sufficiently large fixed exponent,
\[
 \begin{split}
  {\cal D}(Q(\theta))&=\theta,\\
  \|\partial_\theta^i Q(\theta)\|_{L^1\cap H^1}
           &\le N^C\qquad(i=0,1,2) .                                 \tag{F6}
 \end{split}
\]
Derivatives mean real derivatives in any unit directions. In addition (T2) at launch holds uniformly for the fields themselves on the ball with \(H=C\log N\), as do the \(x\)-tail bounds there, with increased constants. We give the uniformity argument to avoid inferring inverse conditioning merely from the direct estimate.

Use the signs for the unperturbed data at the nearest unit grid point. On \(|x|\le C_*N\), the scalar shifts in (L7) and the phases in their complex exponential change by at most \(N^C\|\theta\|\), by separation. For instance differentiate \(\log\beta_i(z_j)\) on this small parameter ball. Up to two derivatives have polynomial size by the same separation, and the bare phase and bare log derivatives cost \(O(1+|x|)\). The signed margins stay above a fixed negative constant. Thus in the residue system (C3) of [synthesis.md](synthesis.md), with these same signs, the coefficients and right sides and their derivatives through order two are polynomially bounded. All denominators between opposite lists stay separated by an inverse power. The unperturbed inverse has polynomial norm by §3 there. By the Neumann series on a sufficiently small inverse-power ball the new inverse has polynomial norm as well. Two differentiations of the linear equations give the same type of bound for derivatives of the residues. Their sum gives the field. One \(x\) derivative, including mixed derivatives, has the same bounds since the only \(x\)-dependence of the system is in exponentials with bounded logarithmic slopes. On \(|x|>C_*N\) all signs agree and all margins exceed \(c|x|\), also for the shifted data, increasing \(C_*\) if needed. Differentiations there cost polynomial factors in \(N,1+|x|\) against the decaying exponential and the matrix is a small perturbation of the identity. These arguments give the second line of (F6), including polynomial pointwise bounds. Take \(A_1\) sufficiently large that \(Q(\theta)\) lies in the direct neighborhood, with the same labeling and log branches. The finite identities in the launch proof give the first line.

For the uniform high derivatives retain as active precisely the original grid labels in (T1). The new inactive coefficients still have size \(O(N^{-C_0})\) for the threshold \(C_0\log N\), and there are \(O(\log N)\) active ones. The proof of (T2) on the large spectral circle uses only a near-identity inactive matrix, fixed bounds on the spectral support, and the number of active labels. It therefore applies throughout this ball. There is no need for high derivatives in \(\theta\).

## 5. A contraction in the command design

Let \(\Pi\) be the finite linear operation (T8), optionally followed by the gate described there. For any fixed \(R>0\), choose the bandwidth constant large enough that
\[
   \sup_{\|\theta\|\le N^{-A_1}}\|\Pi Q(\theta)-Q(\theta)\|_{L^1\cap H^1}
                   \le N^{-R}.                                       \tag{F7}
\]
The \(H^1\) statement follows from (T2) and §6 of the propagation proof. To obtain \(L^1\), use the \(L^2\) estimate at higher accuracy on a fixed interval of size \(O(N)\) containing twice the sample range. For the ungated reconstruction outside it, the kernel translating a sample has modulus at most \(C_m h K(1+K|x-jh|)^{-m}\) for every fixed \(m\), by smoothness of the fixed taper. Recall \(h=\pi/(3K)\). Sum this integrable tail over the \(O(N\log^2N)\) sample positions using \(O(\log N)\) peak bounds. Take \(m\) large. The ideal tails are exponentially small. This proves (F7). For sample vectors in maximum norm, \(\Pi\) from the sample list to \(L^1\cap H^1\) has polynomial operator norm by the same kernel bound and its derivative. The exponents in this last polynomial may be taken independent of every fixed bandwidth constant.

By (F1),(F6),(F7) the real map
\[
    {\cal E}(\theta)={\cal D}(\Pi Q(\theta))-\theta
\]
has supremum at most \(N^{C-R}\) on this ball and second derivative bounded by \(N^{C'}\). Indeed \(\Pi Q(\theta)\) is in the direct ball for all sufficiently large \(R\). Use the pointwise derivative bounds in §4 on the sample list followed by the polynomial operator bound, then the derivative bounds for \({\cal D}\). Both exponents can be fixed before \(R\), allowing a larger lower threshold on \(N\) depending on it.

On the concentric half ball a difference quotient in any unit direction of length \(s=N^{-D}\), \(D>\max(A_1+1,C'+2)\), gives
\[
      \|\partial_\theta {\cal E}\|
                   \le 2N^{C-R}/s+s N^{C'} .
\]
Take \(R\) large enough, depending also on \(p\). Then \(-{\cal E}\) maps the half ball into itself and has Lipschitz constant at most \(1/2\). Starting from zero, repeat
\[
        \theta_{n+1}=\theta_n-{\cal D}(\Pi Q(\theta_n)).
\]
The limit \(\theta_*\) satisfies \({\cal D}(\Pi Q(\theta_*))=0\), with \(\|\theta_*\|\le N^{C-R}\). Equations (F6),(F7) give (F2) for \(q_{\rm cmd}=\Pi Q(\theta_*)\). The iteration bound follows by geometric convergence, and the rounding claim by (F1) in its derivative form throughout the ball and the polynomial sample operator bound. One can choose surplus powers in (F2) for this purpose. This completes the proof.

**What is finite.** The list and bandwidth or support size are finite. An exact analog value is a real number. The limit formula defines it even when the corresponding value cannot be represented by a finite binary word. A finite-precision implementation can omit the correction entirely if only an inverse-power tolerance is required and the interpolation constants are chosen for that accuracy. Finite device percentages in [optics.md](optics.md) are assessed by direct propagation.

