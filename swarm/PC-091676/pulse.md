# Strict Fourier limits and errors tending to zero at any rate

**Status. Proof.** There is a finite IQ command rule with a strict Fourier cutoff tending to infinity **as slowly as desired**. It tolerates preexisting RMS error tending to zero **as slowly as desired** and even permits polynomially small errors after the random settings. The test is the macroscopic measurement of both spectra and intensity, including after propagation. This result differs from [one-phase.md](one-phase.md) in using many independent small controls. It differs from [exact-drive.md](exact-drive.md) in that the perturbed fields need not share every eigenvalue exactly.

The main technical issue here is that a band-limited pulse has tails. Conditioning on one control does not leave the two pieces of a scattering problem on either side independent of that control. We choose where to vary a setting by **maximizing a product of partial transfer norms**. This same maximum bounds the effect of every tail of that pulse. A one-variable bound for a polynomial and its derivative then controls the cost of joining long pieces. It is important to apply this result on a hierarchy of intervals. Charging the whole-train logarithmic precision cost at every join would impose a relation between the bandwidth and the train length.

## 1. Prescription

Take the independent launch \(q=q_N(\cdot,0)\) of [proof.md](proof.md) and a fixed interval \([-CL,CL]\) strictly containing the desired spatial support in slow coordinates. Let \(D=D_L\to\infty\), \(D\le\log(2+L)\). It can be chosen below any prescribed diverging positive bound for sufficiently large \(L\). Set \(h=1/D\) and use the real pulse
\[
     g(u)=\tfrac34\left(\frac{\sin(\pi u/2)}{\pi u/2}\right)^4 ,
              \qquad g(0)=3/4 .
\]
Choose complex base samples \(c_j\), \(|jh|\le CL\), with \(\max|c_j|\le 2\sqrt D\). Put
\[
 p(x)=\sum_{|jh|\le CL} c_j\,g(x/h-j),\qquad
                 \|p-q\|_2=O_{\Pr}(D^{-1/2}\sqrt L).                  \tag{B1}
\]
The norm in (B1) is on the whole real line. The coefficients may depend on the entire ideal realization and may contain coherent errors. We give explicit ways to achieve (B1) below. There is also a version allowing any background with a controlled peak in §5.

Take \(Q\) to be the next power of two at or above \((2+L)^{12}\). Choose \(Z_j\) with independent real and imaginary coordinates, each uniform on \(Q\) equally spaced values spanning \([-1,1]\), all independent of the base commands. Use the same draws for both members of a pair if desired. Send
\[
 \boxed{\quad p_*(x)=\sum_{|jh|\le CL}
              (c_j+D^{-1}Z_j)\,g(x/h-j).\quad}                         \tag{B2}
\]
Continuous uniforms work too. The dither can instead have dyadically rounded magnitude between \(1/(2D)\) and \(1/D\), and the equally spaced grid can use midpoints of equal bins. The Fourier support of (B2) lies in \([-2\pi D,2\pi D]\) in angular units. This is an ideal linear pulse shaper, including all its tails. It has \(O(LD)\) complex commands. With rounded base samples as below it needs \(O(\log(2+L))\) bits per quadrature. No receiver access to the commands is needed.

**Theorem.** For the fNLS solution with this input the ordinary cut spectra and intensity satisfy (R3)–(R4) of [transfer.md](transfer.md) in probability, jointly for any fixed finite collection of patterns, uniformly over compact Euler parameters with a strictly positive lower bound on the slow cell length. This holds also for the input \(p_*+r\) whenever
\[
 \int_{-C_1L}^{C_1L}|r(x)|\,dx\le L^{-60},\qquad
                         \|r\|_2=o_{\Pr}(\sqrt L),                     \tag{B3}
\]
where \(C_1<C\) is any fixed number strictly enclosing the target spatial support. This last error may be chosen **after** the dither. The exponent is a sufficient asymptotic bound. Rounding or filtering by arbitrary amounts after (B2) is not covered. Pure (B2) is strictly band limited. The additional perturbation in (B3) need not be.

**Availability of the base commands.** The Fourier support and \(\int g=1\) follow by convolving four identical boxes of width \(\pi\), each of integral one in the inverse-transform representation. Explicitly the sum of two uniform variables on \([-\pi/2,\pi/2]\) has density \((\pi-|u|)_+/\pi^2\), whose squared integral is \(2/(3\pi)\). Multiplication by \(2\pi\cdot3/4\) gives one. The transform vanishes at every nonzero multiple of \(2\pi\), including the support ends. Fourier coefficients of the continuous sum thus give
\[
 \sum_{j\in\mathbb Z}g(u-j)=1,\qquad
          \big\|\sum a_j g(\cdot/h-j)\big\|_2^2\le h\sum |a_j|^2.       \tag{B4}
\]
The second assertion uses nonnegativity and Jensen's inequality.

Take a received or computed candidate \(q+e\) with \(\|e\|_2\le\epsilon_L\sqrt L\) on the line, \(\epsilon_L\to0\) arbitrary, possibly dependent on \(q\). Reduce \(D\) if needed so \(\epsilon_L\le D^{-1/2}\). For finite-record data extend by zero, with the record strictly enclosing the spatial support and the omitted tail counted in the error. On each bin of width \(h\) centered at \(jh\), take the complex average, project onto the radius-\(\sqrt D\) disk and round the two coordinates to a dyadic lattice of spacing at most \(D^{-1}\) and greater than \(1/(2D)\). Discard indices outside (B1). Equivalently one can budget the errors directly on bin values with \(h\sum|e_j|^2\le L/D\) before clipping. Projection is nonexpansive.

Here are the approximation details. On an enlarged fixed slow interval we have
\(\int(|q_x|^2+|q|^4)=O_{\Pr}(L)\) by the stationary-window moment bounds of [local-law.md](local-law.md), §6, or [transfer.md](transfer.md), §7. Only an integral expectation bound uniform over locations is needed. Outside slow intervals strictly enclosing the support the ideal launch has exponentially small energy with high probability by [coherent.md](coherent.md), §1. We may therefore replace \(q\) for this estimate by a smooth spatial cutoff equal to one on a smaller such interval and supported strictly inside \([-CL,CL]\). This changes the field and its averaged samples in (B4) by negligible \(L^2\), and the derivative and fourth-power bounds for the cutoff field follow by the product rule. Write \(a_j\) for the bin averages of the cutoff field \(v\). Then
\[
   h\sum |a_j|^4\le\int |v|^4,\qquad
   \big\|\sum a_jg(\cdot/h-j)-v\big\|_2^2\le C_g h^2\|v'\|_2^2 .
\]
Indeed in the latter squared error apply Jensen over the pulses and bin averages. For \(y\) in bin \(j\) the density \(g(x/h-j)/h\) is bounded by \(C h^{-1}(1+|x-y|/h)^{-4}\). Use the translation inequality for \(v\) in \(L^2\) and the finite second moment of the bound. Clipping \(a_j\) costs at most \(h\sum |a_j|^4/D\) in squared norm. Rounding, (B4), nonexpansiveness and the input error now give (B1). The dither itself changes the field by at most \(\sqrt2/D\) pointwise and \(O(\sqrt L/D)\) in \(L^2\). Thus the peak bound after interpolation is \(2\sqrt D+\sqrt2/D\), and the total energy in units of \(L\) is correct up to \(o_{\Pr}(1)\) by the ideal mass identity.


## 2. A transfer bound at one join

Fix \(z\) in a compact subset of the upper half-plane. All estimates are uniform on that compact. Let \(T(x,y)\), \(x\le y\), be the normalized transfer for (B2), generated by
\[
         A(x)=\begin{pmatrix}0&p_*(x)\\-\bar p_*(x)&2iz\end{pmatrix}.
\]
The matrix has norm \(O_z(1+\sqrt D)\) and the transfer is contractive. Consider an arbitrary fixed interval \(J=[a,b]\subset[-C_1L,C_1L]\), \(n=b-a\ge1\), and take \(P,R\) each either identity or the projection \(e_1 e_1^*\). Set
\[
   B=\|P T(a,b)R\|,\qquad
   M=\max_{a\le x\le b}\|P T(x,b)\|\,\|T(a,x)R\|.
\]
Thus \(1\ge M\ge B\). Since the least singular value of a normalized transfer over a distance \(t\) is at least \(e^{-2\eta t}\), \(M\ge e^{-2\eta n}\). We claim that for \(s\ge2\), conditional on any admissible base and for large \(D\),
\[
  \Pr(B<e^{-s} M)\le
   C(1+nD)(1+n+s+\log D)^2\big[D^2 e^{-s}+1/Q\big].                     \tag{B5}
\]
Drop the last summand for continuous controls. No interval-end alignment with the grid is required.

**Derivative at the most sensitive cut.** On this event choose a maximizing \(x_0\), and coordinate row and column indices \(i,k\) for which
\[
   u(x)=e_i^*P T(x,b),\quad v(x)=T(a,x)R e_k,\qquad
                    \|u(x_0)\|\|v(x_0)\|\ge M/2 .
\]
Such a choice exists by comparison with the Frobenius norm. The scalar \(F=u(x)v(x)\) is constant in \(x\) and \(|F|\le e^{-s}M\). Define
\[
           E_1=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
           E_2=\begin{pmatrix}0&i\\i&0\end{pmatrix}.
\]
Here the italic \(i\) in the matrix denotes the imaginary unit. For at least one \(E_\sigma\),
\[
                     |u(x_0)E_\sigma v(x_0)|\ge c_0 M .
\]
In fact, with the vectors normalized, their scalar product (row times column) has modulus at most \(2e^{-2}<1\). Simultaneous vanishing for both generators forces \(u_1v_2=u_2v_1=0\), hence the vectors lie on the same coordinate and the scalar has modulus one. Use compactness. At every other \(x\) we have \(|u E_\sigma v|\le M\). Its derivative is \(u[E_\sigma,A]v\), bounded by \(C_z(1+\sqrt D)M\). This derivative bound uses the very same \(M\), even far outside the main lobe of the pulse.

Choose a grid index \(j\) nearest \(x_0/h\). It is among the controls because of the outer margin \(C-C_1\). For the corresponding real or imaginary coordinate \(t\) of \(Z_j\),
\[
          \partial_t F=D^{-1}\int_J g(x/h-j)u(x)E_\sigma v(x)\,dx .
\]
The integral of the pulse on \(J\) is at least \(c h\), by a one-sided segment of length \(h/2\) from \(x_0\), and \(\int_J g(x/h-j)|x-x_0|\,dx=O(h^2)\). Replacing the matrix element by its central value costs \(O_z((1+\sqrt D)h^2 M)=o(hM)\) inside the integral. Thus
\[
          |\partial_t F|\ge cD^{-2}M,\qquad
          |F|\le C D^2 e^{-s} |\partial_t F| .                          \tag{B6}
\]
We will sum over the \(O(1+nD)\) possible coordinates, both quadratures, and the four scalar entries. None of these choices has to be fixed before the controls are drawn.

**One-dimensional estimate.** Fix all the other controls and one choice of entry and coordinate. The function \(F(t)\) is given by an entire series in the real parameter \(t\) by varying the indicated generator linearly, using analytic continuation of this real-linear dependence. Expansion about \(t=0\) has coefficient of order \(k\) bounded by \(D^{-2k}/k!\), by contraction of the unperturbed pieces and ordered integration of the one pulse. Thus on \([-1,1]\) a polynomial of degree
\(m\le C_z(1+n+s+\log D)\)
approximates both value and first derivative (by differentiating the polynomial), with errors at most
\(c' D^{-2} e^{-s-2\eta n}\)
for arbitrarily small fixed \(c'>0\). For example the joint tail is bounded by \(C 2^{-m}\). Consequently at every point in (B6) the polynomial \(P_m\) has nonzero derivative and
\[
             |P_m(t)|\le C D^2 e^{-s}|P_m'(t)|.
\]
If the polynomial is constant there are no such points. Otherwise at least one of its at most \(m\) complex roots is within \(C m D^2 e^{-s}\) of \(t\). Indeed at a nonroot this follows by taking the absolute value of the sum of simple fractions for \(P_m'/P_m\), counting multiplicity. Each such disk contains a fraction at most \(C m D^2 e^{-s}+1/Q\) of the allowed values. The union bound over roots, and then over entries and indices, proves (B5). The deliberately loose squared degree factor suffices even for the finite grid.

**Consequence for a join.** Write \(W_J=-\log\|T(a,b)\|\). For a specified cut \(c\in J\), let \(J_1,J_2\) be the two pieces. Taking \(P=R=I\),
\[
 0\le W_J-W_{J_1}-W_{J_2}\le \log(M/B)\le\eta n,\qquad
   \mathbb E[W_J-W_{J_1}-W_{J_2}]\le C_z\log(2+nD).                    \tag{B7}
\]
The expectation may be conditioned on the base. Integrate (B5) up to \(\eta n\). The grid term costs at most \(C(1+nD)(1+n+\log D)^2 n/Q=o(1)\) since \(D\le\log(2+L)\), \(n\le 2C_1 L\). The other term, capped at one, integrates to \(O_z(\log(2+nD))\) by breaking the integral at a large multiple of this logarithm.

For scalar readout, take first \(P=I,R=e_1e_1^*\) and then \(P=R=e_1e_1^*\). The respective maxima at least equal \(\|T(a,b)\|\) (take \(x=a\)) and \(\|T(a,b)e_1\|\) (take \(x=b\)). Hence
\[
       \Pr\bigl(|a_J|< L^{-20}\|T(a,b)\|\bigr)=o(L^{-5})               \tag{B8}
\]
by (B5) at \(s=10\log L\) and the same size limits. Here \(a_J=T(a,b)_{11}\) and the bound is uniform in fixed intervals of lengths \(1\le n\le 2C_1L\). The events for different intervals need not be independent. We use probabilities for the scalar, since a discrete control alphabet permits exact zeros at particular arguments.

## 3. From elementary cells to the full record

Fix a rational slow interval \([A,B]\subset(-C_1,C_1)\) and let \(I=[LA,LB]\), \(\ell=L(B-A)\). All following spectral estimates use area on a fixed probe compact \(K\Subset\mathbb H\). Divide \(I\) into \(2^k\) equal blocks of lengths between \(b_0=(1+\log D)^2\) and \(2b_0\). With (B1), (B4) the \(L^1(I)\) field error relative to the ideal launch is \(O_{\Pr}(D^{-1/2}\ell)\). By (N6) of [noise.md](noise.md), with \(b=b_0\) there,
\[
         L^{-1}\sum_{\text{blocks }J} W_J
               \longrightarrow G[F_0(B)-F_0(A)]\quad
                 \text{in } L^1(K)\text{ in probability}.             \tag{B9}
\]
Indeed the bound there is \(O_{\Pr}(\log(2+b_0)/b_0+D^{-1/2}b_0^{C_2})\) for some fixed \(C_2\), tending to zero. The signed Green increments in that proof telescope and have the indicated limit by comparison to the ideal measured transmission. This application is simultaneous over perturbations of the stated size. The fact that the base might depend on the ideal field causes no change.

Now join adjacent pairs, then pairs of pairs and so on up to the full \(I\). At the level with joined length \(n\) there are exactly \(\ell/n\) joins. From (B7), nonnegativity and the geometric series,
\[
 \frac1L\mathbb E\int_K
    \left(W_I-\sum_{\text{blocks }J}W_J\right)dA
   \le C_K\sum_{j\ge1}\frac{\log(2+2^{j+1}b_0 D)}{2^j b_0}
   = O_K\left(\frac{\log(2+b_0 D)}{b_0}\right)=o(1).                    \tag{B10}
\]
This step is why even \(D\) growing much more slowly than \(\log L\) works. Thus the norm of the entire transfer has the desired log. By (B8) and Fubini the scalar log agrees after normalization, in area measure in probability. The negative scalar logs divided by \(L\) are precompact in local \(L^1\) on bounded energy events, as follows from (R5) and §3 of [transfer.md](transfer.md). Alternatively (Z6) of [one-phase.md](one-phase.md) gives bounded local \(L^2\) in probability directly. Consequently they have that same limit in local \(L^1\). Applying the Laplacian gives the ordinary measured spectra.

One can choose \(C_1\) rational strictly between the support radius and the given margin, using an arbitrarily small decrease if necessary. The same proof applies to intervals with endpoints equal to \(\pm C_1\). Equivalence with (R2) follows exactly as in §9 of [transfer.md](transfer.md), with the following padding detail. The tests so far only cover the inner record. On the two outer margins between an intermediate fixed enclosing interval and \(\pm C_1L\), the energy is \(o_{\Pr}(L)\), likewise **all** the exterior energy. Thus any rational interval overlapping the record can be extended across the exterior as in that proof, provided the pad is long enough. We give the extension argument below without requiring long padding.


Fix a larger rational test interval. If it does not reach the intermediate enclosing interval, the entire energy there is \(o_{\Pr}(L)\), and (R5) suffices. Otherwise trim the ends to \([-C_1L,C_1L]\) where necessary. At each trimmed end leave a fixed positive length \(d\) in slow units inside this record, still outside the intermediate interval. Factor the resulting measured transfer as
\[
                 T_{\rm trimmed}=T_{\rm right}\,T_{\rm middle}\,T_{\rm left},
\]
with the short pads as end factors (identity when untrimmed). The scalar from the trimmed record is \(e_1^*T_{\rm trimmed}e_1\). For a trimmed left end the actual incoming vector through the extra exterior and the pad, and its counterpart \(T_{\rm left}e_1\), have norms at most one and at least \(e^{-o(L)}\) along subsequences almost everywhere in the probe. This follows from their scalar entries by (R5) and the negligible energy. Their determinant is at most \(e^{-2\eta Ld}\) in modulus, by contractivity of the incoming part and the determinant of the common pad. Hence one vector is a scalar of modulus \(e^{o(L)}\) times the other, up to norm error \(e^{-2\eta Ld+o(L)}\), by orthogonal projection. The two right rows satisfy the same comparison. It follows that the new scalar is a multiple of the trimmed scalar of modulus factor \(e^{o(L)}\), with absolute error at most
\[
             \|T_{\rm middle}\| e^{-2\eta Ld+o(L)} .
\]
The trimmed scalar and the middle norm have the **same leading log**, by (B8)–(B10) on both intervals and the absence of target in the pads. Thus the error is relatively negligible at almost every such probe. As before, energy compactness gives the full scalar conclusion. All limits used here can be taken along further subsequences on which the area-in-probability statements hold almost everywhere, giving convergence in probability for the extended record. This proves (R15) on every rational interval. The total intensity hypothesis follows from (B1)–(B4). This proves the theorem without the extra error (B3).

## 4. Allowing further rounding and tails

We show that all the inner-record arguments survive (B3). At a fixed probe and interval \(I\) as in §3, apply (B5) with identity projections and \(s=10\log L\) to each subinterval of length at least one with endpoints on a unit mesh of \(I\), including both ends as mesh points. There are \(O(L^2)\) and each failure probability is \(o(L^{-5})\). The ratio for shorter intervals is at most \(e^\eta\). Moving either endpoint by at most one costs a fixed factor in transfer norm because the least singular value of the added or removed factor is at least \(e^{-2\eta}\). In fact for any subinterval use the mesh interval containing it with endpoints changed by at most one and the very same cut \(x\). Consequently outside an event of probability \(o(1)\), for every \(a\le x\le b\) in \(I\),
\[
           \|T(x,b)\|\|T(a,x)\|\le C_K L^{10}\|T(a,b)\| .              \tag{B11}
\]
Iteration bounds the product of segment norms after \(k\) cuts by \((C_K L^{10})^k\) times the original norm. Ordered expansion for the field error thus bounds the norm of the transfer change on \(I\) by
\[
                        \|T_I\|(\exp(C_K L^{10}\|r\|_{1,I})-1).
\]
By (B8) this is \(o(|a_I|)\) outside another such event. Fubini, the uniformity over \(r\), and the energy bound transfer the entire proof in §3 to \(p_*+r\), with (B3) used on the exterior only in \(L^2\). This proves the stated simultaneous form. For example small enough additional uniform rounding of the **final coefficients** is covered with \(O(\log(2+L))\) bits even if no part of this additional error is independent.

## 5. Variants and scope

* The proof works if the interpolated base is replaced by **any** waveform \(p\) satisfying the distance in (B1) and \(\|p\|_\infty=o(D)\) on \([-C_1L,C_1L]\), and we add the dither sum in (B2). Indeed §2 only used \(h(1+\|p\|_\infty)=o(1)\) there and the individual pulse integrals. This includes a background with a different band limit. The final band limit is then at most the larger one. A bound in probability on the peak of this order suffices by conditioning on the base. A clipping or distortion occurring after the dither is a different error.
* We can take \(D\) a power of two, so an implementation with a dyadic control grid uses only dyadic sample arithmetic before the linear shaper. Different nonnegative pulse shapes with enough decay, the partition of unity and the one-sided integral bound give the same estimates. There is no need to isolate individual pulses by guard intervals.
* At the **receiver** the same argument can be applied digitally to one cell, replacing \(L\) by its length and \(D\) by the corresponding slow bandwidth parameter. In particular for a cut of the independent field with the same RMS approximation and peak assumptions on that cut, one can add the pulses just on indices with centers up to one mesh beyond it. Equations (B9)–(B10) and (B8) apply to that cell directly, including mesoscopic cells using (N6) and the ideal convergence on those cells. No propagation theorem at mesoscopic lengths for the perturbed launch is inferred.
* The result is an asymptotic tolerance statement about measured populations. The number \(Q\) has a deliberately high exponent and gives no practical SNR threshold. One can take continuous independent controls for the proof of (B5)–(B10). The sharp distinction from the independent-bin model of [noise.md](noise.md) is that **every** variable here can change the field on the entire interval. This is why a conditional argument at just the geometrical join would be insufficient.


## 6. Example IQ file

**Numerical.** The [program](code/pulse.py) accepts sampled complex arrays with uniform spacing `dx` and uses that spacing as \(h\). The [example IQ commands](results/pulse.npz) use the two fine launch traces in [launch_pair.npz](results/launch_pair.npz) as the base samples before clipping and rounding. Direct point samples in place of bin averages have the same order of integrated approximation error for the ideal launch since \(h\sum |q(jh)-a_j|^2\le h^2\int |q_x|^2\) on the bins. This particular example uses \(D\simeq24.07\), above the slow-bandwidth design schedule at this finite size. The theorem specifies an asymptotic sequence and a sufficient growth restriction on \(D\). It supplies no error bound for this pair.

~~~sh
python3 submission/code/pulse.py submission/results/launch_pair.npz .tmp/pulse.npz --seed 584014 --check
~~~

Use unit \(2^{-14}\) on `base`, with axes arm, quadrature (I,Q), center index \(j\) starting at zero. Place pulse centers at `x0` plus \(jh\). Add to both arms the same dither in each quadrature, of value
\[
                    2^{-5}(2k+1-2^{85})\,2^{-85},
\]
where \(k\) is the unsigned integer in `index_be` for that quadrature and center, most significant byte first. All 85 bits are recorded. As elsewhere the program uses pseudorandom trials. The [diagnostic](results/pulse.json) uses binary64 for numerical evaluation. It compares direct summation at six locations with the zero-padded convolution, giving maximum absolute error below \(10^{-14}\). The relative field error evaluated on the sample grid is .02756 in each arm. The angular cutoff \(2\pi D\simeq151.25\) exceeds that of the \(K_b=14\) test by over a factor of ten. This example illustrates the rule and does not reduce the device requirements of [optics.md](optics.md).

In the two central unit cells at launch the changes in the twelve Jensen densities vs the sampled reference are under .000001. On the pulse-shaped field, doubling the number of angles from 48 to 96 changes the measured densities by under .000001, and halving the readout spacing from \(h/2\) to \(h/4\) at 48 angles changes them by under .000000006 and the intensities by under .000002. These are numerical refinement checks of finite measurements, without any sharp bound on the change of individual poles. No propagation observation is inferred from this one launch example.

