# 33. The monochromatic plane sheet

**Proved.** In this section we prove (28.5) and (28.6) including the contribution of all momenta on the normal line. Use $P=P(E)$, $L=L(E)$, $W=W_E$, $m^2$ as in Section 32, and signed scalar $p$ on a line of momenta $pn$. All matrix norms in the Fourier integral refer to the transverse space.

## 33.1 Fixed energy and the need for an integrated estimate

At positive imaginary energy the mean physical propagator is translation invariant and is the multiplier $G$ by the superposition identity of Section 30.1. A plane sheet source with constant transverse vector density has spectrum supported on the normal line with that constant amplitude. The inverse Fourier convention thus gives the integral of (28.5) after projecting the observation as well. This formula can equivalently be obtained by smoothing the source in the longitudinal direction and using wider and wider transverse cutoffs. For the latter use transverse Fourier approximate identities of mass one, with compact support shrinking to zero, and pass first with the longitudinal smoothing fixed, using continuity of the momentum symbol and its boundedness upstairs. Then remove the longitudinal smoothing by (32.3). At fixed $E$ the estimates in Section 32.1 give an integrable majorant independent of small positive height. They justify the same formula at the outgoing limit. There is an integrable first derivative in $p$. Integrating by parts gives (28.5), since the Fourier transform of an integrable function tends to zero by approximation by finite step functions. This conclusion at fixed frequency does not use a scaling limit.

For (28.6) we need the absolute error in the momentum integral, in units of $1/\sqrt E$, to go to zero. Using pointwise errors through a region of width much larger than the peak could lose this accuracy. We first prove an integrated bound for a truncated stationary inverse, then use that bound both for discarding the two transition levels and for bringing the Fourier integral to the real axis.

## 33.2 Reference inverse

Let $S_f$ be (29.3) on stationary space for levels $<L$ and any constant addition $|s|\le1/8$, with the prescribed common $h$. In this section subscript $f$ on operators means this truncation, and the symbol $f$ on its own elsewhere denotes ball volume. For $z_\delta=E+i\delta W$ with fixed $\delta>0$, $pn$ as shift in $D$, write $R_f=S_f(z_\delta)^{-1}$. For any transverse constant unit vector $e$,
$$
 \int_{|p|\le b_0/4}
             \big(\|R_f e\|^2+\|R_f^* e\|^2\big)\,dp
                 \le \frac{C_\delta}{W\sqrt E}.                \tag{33.1}
$$
Uniformity in $s$ is important. Put
$$
     q_s^2=\begin{cases}
       m^2 z_\delta+C_{<L}(s) z_\delta^2&\text{scalar},\\
       (1+C_{<L}(s))z_\delta&\text{Maxwell}.
     \end{cases}
$$
The real part is comparable to $E$ and the imaginary part to $\delta W$. For $|p|\le M_L\sqrt E$, (31.5) gives, with $G_f=P_0 R_f P_0$,
$$
     \left\|T_n G_f T_n-\frac{\mathbf1}{p^2-q_s^2}\right\|
          \le C_\delta H_L^{30} E^\mu\, |p^2-q_s^2|^{-2}.
                                                               \tag{33.2}
$$
Indeed the reference matrix inverse has norm at most $C_\delta/W$ including the longitudinal mode. The correction times this norm is $o(1)$, so expand the inverse by a geometric series, keeping the two outside inverse factors on the transverse vectors. The scalar integral of $|p^2-q_s^2|^{-2}$ over the real line is at most $C_\delta/(W\sqrt E)$. In a fixed relative neighborhood of $\sqrt{\operatorname{Re} q_s^2}$ on the positive half-line change variable to $p^2-\operatorname{Re} q_s^2$ and integrate the Cauchy kernel. The remaining tails cost $O(E^{-3/2})$, sufficient since $W\le E$. Double for negative $p$. Thus the integral of the imaginary part of the diagonal compression here is $O_\delta(E^{-1/2})$. By (29.5),
$$
 \operatorname{Im}\langle e,R_f e\rangle
   \ \ge\ c\delta W\,\|R_f e\|^2,\qquad
 \operatorname{Im}\langle e,R_f e\rangle
   \ \ge\ c\delta W\,\|R_f^* e\|^2 .
$$
Use the two factorizations of the difference of an inverse and its adjoint. On the rest of $|p|\le b_0/4$ the free part $A_b-z_\delta M$ on $e$ is bounded below by $c p^2$ in modulus. The identity using this free inverse on the input and $\|S_f^{-1}\|\le C_\delta/W$ yields
$$
                  \|R_f e\|+\|R_f^* e\|\le C_\delta H_L^{-1}/p^2 .
$$
Its squared integral for $|p|>M_L\sqrt E$ costs $C_\delta H_L^{-2} M_L^{-3} E^{-3/2}$, sufficient by $M_L=H_L^{-2}$. This proves (33.1). The last estimate also bounds the **first** power integral there by $C_\delta H_L/\sqrt E$. Together with (33.2), it proves
$$
  \sqrt E\!\int_{|p|\le b_0/4}\!\!
            \left\|T_n G_f T_n-\frac{\mathbf1}{p^2-q_s^2}\right\|\,dp
                   = o(1) .                                    \tag{33.3}
$$

## 33.3 Estimates uniform in the outgoing height

Here it is simpler to freeze all levels $\ge L+2$ first. For $E^{10}\le\eta\le W$ the exterior replacement and exceptional event incur an error $O(E^{100})$ on the low region in $G$ and its first $z$ derivative. Indeed use the packet in Section 30.1 and on the good event of (32.4) replace those levels everywhere by their common values. The cost in the box comparison is smaller than any power. The conditional law of the resulting constant levels is the product of the original one-site laws and is independent of the remaining levels. The exceptional probability is $O(E^{600})$ against norms $O(\eta^{-2})$. In this paragraph the finite-packet approximation should also be counted: for derivative orders zero and one this costs
$C r_1^{-1}\eta^{-3}\le C\eta^{13}\le C E^{13}$
in passing each way. Thus we use the overall error $O(E^{13})$ below. Equivalently one may increase the powers in the spatial cutoffs if a smaller error is desired.

The result is an ordinary average over $s=S_L^0$ of **stationary** resolvents with transitions $L,L+1$ still present. For a fixed $s$ the latter stationary space also realizes the law used for $S_f$, simply by ignoring those two levels. Denote the new $S$ by $S_c$. We have
$$
                 \|S_c(z_\delta)-S_f(z_\delta)\|
                              \le C E^\mu L^{-2} =o(W).
$$
Thus $\|S_c(z_\delta)^{-1}e\|\le 2\|R_f e\|$ by the inverse identity for each fixed $\delta>0$ and $E$ sufficiently small, and likewise for adjoints. Pairing again by the inverse identity, (33.1) shows that the integrated error in the transverse compression multiplied by $\sqrt E$ is $O_\delta(E^\mu L^{-2}/W)=o(1)$. In particular, for $0<\delta\le1$ fixed,
$$
 \sqrt E\int_{|p|\le b_0/4}
 \left\|G^\perp_{pn}(z_\delta)
                   -\mathbb E_{S_L^0} (p^2-q_{S_L^0}^2)^{-1}\mathbf1\right\| dp
         \longrightarrow0 .                                   \tag{33.4}
$$
Here we used (33.3) and fixed dimension. We used $\delta\le1$ just for the range of the freezing statement.

The next bound has a constant independent of the height:
$$
        \int_{|p|\le b_0/4}\|\partial_z G^\perp_{pn}(E+i\eta)\|\,dp
                    \le C/(W\sqrt E),\qquad E^{10}\le\eta\le W .
                                                               \tag{33.5}
$$
To see this, in the frozen law repeat Sections 30.2–30.4 on stationary space. Now the active variables are **one** $U_l$ per level $L+2\le l\le 2L+4$ in the random shift $s$. Vary them along (30.4), with $n=L$ there, keeping all other terms of $s$ fixed. No exterior comparison is needed. The extension $S_c^a$ obeys (30.8) on stationary space, since the sign and other estimates held there. At any real value on the integration line and any $0<y\le y_0$ compare to $R_f$ with the corresponding real $s$ and $\delta=1$. Uniformly,
$$
       \|S_c^a(t,y; E+i\eta)-S_f(E+i W)\|\le CW .
$$
The real transition cost is $o(W)$, the complex tilt cost is $O(E^\mu h_L y)=O(W)$, with $h_L$ as in (30.4), and the energy derivative is bounded. Thus for $D=(S_c^a)^{-1}$ one has
$$
             \|D e\|\le (C/y)\|R_f e\|,\qquad
             \|D^* e\|\le (C/y)\|R_f^* e\| .                   \tag{33.6}
$$
Indeed use $D=R_f+D(S_f-S_c^a)R_f$ and the same comparison with adjoints. The $s$ on the right is **real**. In particular the bound (33.1) applies.

Test $\partial_z D=-D(\partial_z S_c^a)D$ between constant transverse unit vectors. Its absolute integral in $p$ is bounded by $C y^{-2}/(W\sqrt E)$ by (33.6), (33.1) and Cauchy–Schwarz. Applying $\partial_t+i\varsigma\partial_y$ to this expression inserts an extra factor bounded by $C y^9$ in this bound. For an end inverse use (30.9) with $l=0$ and the additional inverse norm $C/(Wy)$; for the middle factor use (30.9) with $l=1$. The differentiated density obeys (30.6)–(30.7). Integrating the top and area terms as in Section 30.4 gives (33.5), since $y^9 y^{-2}$ is integrable. The small freezing error already noted is harmless.

The first derivative estimate in (30.2) and (32.1) gives a total cost $\le CE^{10}/W^2$ in moving through the remaining heights below $E^{10}$, even with the fixed length of the low momentum interval. After multiplying by $\sqrt E$ this tends to zero. Integrate (33.5) for the other heights to conclude
$$
 \limsup_{E\downarrow0}
      \sqrt E\int_{|p|\le b_0/4}
    \|G^\perp_{pn}(E+i0)-G^\perp_{pn}(E+i\delta W)\|\,dp
                    \le C\delta .                             \tag{33.7}
$$
This step controls an entire momentum integral on the boundary. A weak convergence of spectral measures alone would not establish it.

## 33.4 Evaluating the sheet

The scaled contribution of $|p|\ge b_0/4$ is $o(1)$ by (32.3), since $P\asymp\sqrt E$ and $\sqrt E/H_L\to0$. The corresponding tail for the model kernels in (33.4) has the same property by the elementary $C/p^2$ bound. For $y>0$ use the root $q_s$ with positive imaginary part. The full transform of $(p^2-q_s^2)^{-1}$ with inverse frequency factor $1/(2\pi)$ is $i e^{iq_s y}/(2q_s)$, by closing in the upper half-plane. Thus (33.4) and (33.7) reduce the left side of (28.6), up to an error of limsup at most $C\delta$, to
$$
     i\,\mathbb E\left[
         \frac{P}{q_s}\,
          \exp\left(i\,\frac{2P}{q_s+P}
                         \frac{q_s^2-P^2}{W}\,u\right)\right]\mathbf1,
                   \qquad s=S_L^0 .
$$
Both prefactors $P/q_s,\,2P/(q_s+P)$ tend uniformly to one. By (32.6) the scaled difference is $D_* S_L^0/H_L+i m^2\delta+o(1)$. It is tight, and the exponential in the display has modulus at most one. Use the normal convergence in Section 32.3, first on a bounded interval of scaled differences and then sending its radius to infinity. Equivalently use the characteristic function and the bounded second moments to justify the small changes in factors. The result is $i e^{-m^2\delta u}e^{-D_*^2 u^2/2}\mathbf1$, uniformly for bounded positive $u$. Letting $\delta\downarrow0$ gives (28.6). This completes the pointwise-frequency bulk example.

**Numerical.** [check_gaussian.py](../scripts/check_gaussian.py) and [its output](../data/check_gaussian.txt) check the integrated resolvent comparisons, convergence of the product characteristic function for the actual shift distribution, and the sheet residue scaling. These finite checks concern components of the proof. The physical scales needed for the hierarchical limit have not been simulated.
