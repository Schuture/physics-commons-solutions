# Locating the solitons and testing an interior tracer

**Status. Proof.** There is a field observable for a tagged trajectory in this gas even at a spectral point surrounded by the other poles. We locate **all** original tags at Euler order, then derive diffusive fluctuations for a single extra tracer initially localized at a prescribed physical point. Positions use the bound-state eigenfunctions of the complex optical field. They need not track visible intensity maxima.

## 1. Results

For a simple pole \(z\) use the probability measure on the physical line proportional to the squared Euclidean norm of its decaying Zakharov–Shabat eigenfunction. Use as its position the mean, any fixed quantile strictly between zero and one, or a global maximum point of this density. These definitions require the full-line spectral problem, unlike the local DOS measurements of the other results.

**All original solitons.** In the main preparation with probability \(1-O(N^{-P})\) for each fixed \(P\), simultaneously for all labels and bounded Euler times, each of these positions is within \(C_P\sqrt N\log^2 N\) of \(L X_j(T)\), where
\[
              h(X_j(T),T,z_j)=Y_j+v(z_j)T,\qquad
              X_j'(T)=s(X_j(T),T,z_j).                                  \tag{Tg1}
\]
In particular \(X_j(0)=U_j\), the requested random physical position on the slow scale. This also holds for a single added pole at a deterministic \(z\in\mathbb H\), with fixed bounded \(Y\) and \(\log|b|=2\eta L Y+O(1)\). It is a law for a measured trajectory at macroscopic resolution. It does not assert unique microscopic trajectories through each collision.

**Tracer initially localized at a physical point.** Fix any \(z\in\mathbb H\), inside or outside the spectral support, and \((x_0,t_0)=(L X_0,L T_0)\). For a background prepared by the main rule form \(\Psi=D\exp[-i(zx+2z^2t)\sigma_3]\) of §3 of [proof.md](proof.md). Insert a pole at \(z\) by (10), using any phase and
\[
                |b|=\frac{\|\Psi(x_0,t_0,z)e_1\|}
                            {\|\Psi(x_0,t_0,z)e_2\|}.                     \tag{Tg2}
\]
All inputs at this design point can be computed from the background discrete data at launch. Its actual position \(P_N(t_0)\) in the new field is \(x_0+O_{\Pr}(1)\). Define \(\bar X\) by
\[
       h(\bar X(T),T,z)=h(X_0,T_0,z)+v(z)(T-T_0).
\]
Write \(f,s,p=f/(1-K f)\) for the local state and velocities at the base, with \(u(z)=\eta-G f(z)>0\). For \(G_z(w)=G(z,w)\) let
\[
    H_z=(I+G(p/\eta))^{-1}G_z,\qquad
    \sigma_z^2=\frac{\displaystyle\int f(w)|s(z)-s(w)|\,H_z(w)^2\,dA(w)}
                       {u(z)^2}.                                        \tag{Tg3}
\]
The operator in the inverse is identity plus the Green operator applied after multiplication by \(p(w)/\Im w\). For a probe on the support define \(H_z\) as \(G_z\) plus a continuous correction, as explained in §4. Then for **every** \(n\to\infty,\ n/L\to0\),
\[
 \frac{P_N(t_0+n\tau)-L\bar X(T_0+n\tau/L)}{\sqrt n}
             \ \Longrightarrow\ \sigma_z\,\mathsf B(\tau)                \tag{Tg4}
\]
jointly at any fixed finite list of real \(\tau\). Here \(\mathsf B\) is standard two-sided Brownian motion, with independent positive and negative halves. This states finite-dimensional distribution convergence. The result is joint for the different stated position conventions for a given tracer, with the *same* limit. The deterministic centering includes refraction. The local straight line \(x_0+n\tau s(z)\) suffices when \(n^{3/2}/L\to0\). The variance parameter is strictly positive whenever the local areal state has positive mass.

A diffusive quasiparticle law with squared dressed shift and relative speed is a prediction of generalized hydrodynamics. See [Gopalakrishnan et al., Eq. (6)](https://arxiv.org/pdf/1809.02126#page=4), where the statistical factor is for their filling convention. Here the statistics come from the specified pole and placement sampling and the position is defined in the actual focusing field. The scale difference in (Tg4) comes from spatially localizing a tracer before comparing its positions. Unconditioned placement with prescribed *macroscopic* \(Y\) alone involves the ambient fluctuations on the scale of the whole launch.

## 2. A finite identity and its Euler estimate

Omit the tag from the background, whether it is one of the original labels or an additional one. Let \(B\) denote the background scalar Blaschke product, \(D,\Psi\) its matrices and \(y=\Psi(z)(e_1+b e_2)\). The new first Jost column at the tag is \((I-P_y)\Psi(z)e_1\) by (10), so its squared norm is
\[
               \frac{|bB(z)|^2}{\|y\|^2}.                               \tag{Tg5}
\]
This follows from the determinant of the two columns \(\Psi(z)e_1,y\). In particular the position can be calculated from the new field alone by finding the normalized decaying solution, without using the construction or its sign choices. Simplicity and distinctness hold almost surely. The formulas in terms of the background will be used to analyze its law.

Use the optimizing signs of the background at a cut, put \(g=\sum_{+}G(z,z_i)\), \(g_{\rm all}=\sum_i G(z,z_i)\), and let \(E=D\operatorname{diag}(1/B_+,1/B_-)\) as in [readout.md](readout.md). Put
\[
        C=\tfrac12(\log|b|-g_{\rm all}),\qquad
        R(x,t)=\eta(x-v(z)t)-g(x,t)+g_{\rm all}/2-\tfrac12\log|b|.
\]
Then, exactly,
\[
 \left|\log\|y\|-C-|R|\right|\le\log\|E\|+\log 2,\qquad
 \big|\log\|\Psi e_1\|-C-R\big|,\ 
 \big|\log\|b\Psi e_2\|-C+R\big|\le\log\|E\|.                           \tag{Tg6}
\]
Indeed the moduli before left multiplication by \(E\) are \(e^{C+R},e^{C-R}\), and \(\|E^{-1}\|=\|E\|\). No phase lower bound enters.

At each deterministic cut use (P1) and (15), retaining the original scale \(L\) for a deletion. With high probability as in the main proof,
\[
     \log\|E\|\le C_P\log N,\quad
     g=L GF(X,T,\cdot)(z)+O(\sqrt N\log^2 N),\quad
     g_{\rm all}=L Gm(z)+O(\sqrt N\log N).
\]
Indeed the optimizer differs from the reference set in at most \(O(\sqrt N\log N)\) labels, each contribution bounded by \(O(\log N)\), and use the reference concentration estimates. In the deletion case condition on the tag, so all estimates for a fixed probe apply, uniformly in its compact. The finite factorial estimates underlying (P1) only use the \(C/N\) density bound (L6), unchanged under deletion. A union bound allows every tag and a fixed polynomial mesh of cuts. We get
\[
             \log\|y\|=C+\eta L|h(X,T,z)-v(z)T-Y|
                                +O(\sqrt N\log^2 N)                      \tag{Tg7}
\]
on any fixed Euler rectangle, uniformly. To extend from a mesh use \(|\partial_x\log\|y\||\le\eta\) by the spatial Lax equation, and a polynomial bound on \(|\partial_t\log\|y\||\) by the time equation. For instance (10) at infinity gives an \(O(N)\) bound on \(q\) and \(O(N^2)\) on \(q_x\) by the next coefficient and the \(x\)-equation. A mesh of spacing \(N^{-4}\) in physical variables suffices. The target is Lipschitz on the rectangle.

The equation in (Tg1) has a unique solution since \(h_X>0\) and \(h-X\) is bounded. The velocity identity follows from \(h_T+s h_X=v\). On a compact containing these curves, the absolute term in (Tg7) grows at least as a positive constant times physical distance from them. Outside a sufficiently large \(O(N)\) interval we have \(\log\|y\|\ge C+c|x|\), since \(\|D\|\le1,\ s_{\min}(D)\ge |B(z)|=\exp(-g_{\rm all})\), and \(|C|,|\log|b||,|t|=O(N)\). Thus after removing the constant in (Tg5), the value of \(\|y\|^{-2}\) integrated over a unit interval about the predicted point beats both the mass and the first absolute distance moment outside \(C'_P\sqrt N\log^2 N\) by an exponentially large factor in that scale. Its maximum is inside as well. This proves the first assertion. Formula (Tg2) similarly makes \(\log|b|=2\eta L(h(X_0,T_0,z)-vT_0)+O_{\Pr}(\sqrt N\log^2 N)\), sufficient at Euler order.

## 3. A strict gap with summable tails

For controlling whole-line positions on much shorter scales, we prove a bound independent of how fast the physical separation \(d\) grows relative to \(N\). At deterministic cuts \(a,a+d\) at the same time and a deterministic spectral probe \(z\) in a fixed compact, for every \(P>0\), with failure probability \(O(d^{-P})\) as \(d\to\infty\),
\[
                    \eta d-g(a+d)+g(a)\ge c d .                         \tag{Tg8}
\]
Here \(c>0\) can be chosen uniformly for the cuts. In fact no changed sign goes from plus to minus on this event. The proof uses no continuum fluctuation estimate. We detail it also because it gives a stronger version of (P5) for a fixed probe.

Use (P3),(P4) of the receiver proof at scale \(d\). Their finite arguments apply uniformly in the location and time since (L6) is uniform, including when the distance exceeds the launch length. Let \(\delta_i\) be the change of channel-one membership. There are \(O(d)\) changes, their initial margins \(d_i\) are at most \(C d^2\), and mutual distances of the changed labels and their distances to a fixed probe exceed \(d^{-b_0}\) for a large fixed \(b_0\), with the stated probability. Replace each changed charge by a circle of radius \(d^{-2b_0-10}\) as there. Let
\[
            \mu_d=d^{-1}\sum_i\delta_i\,\text{(unit circle mass at label \(i\))},
                  \qquad U_d(w)=\Im w-G\mu_d(w).
\]
The maximum-principle proof of (P4) gives everywhere
\[
        -C\log d/d\le U_d(w)\le \Im w+C\log d/d.
\]
At a positive change the increase of the raw bracket (L7) is the sum of the two nonnegative margins. It is \(2d U_d(z_i)+O(\log d)\), including the removal of the self term. Thus \(d_i\le 2d U_d(z_i)+C\log d\). At a negative change the same increase is the negative of the sum of the margins, so \(d_i\le C\log d\). In particular all changes have initial margins at most \(C' d\).

We impose one more simultaneous event. For every square \(Q\) of a dyadic grid covering the support, from fixed size down to side \(d^{-2b_0-12}\) (rounded down dyadically), and integer \(1\le l\le C'd+1\),
\[
                  \#\{z_i\in Q,\ d_i\le l\}\le C l |Q|+C_P\log d .       \tag{Tg9}
\]
Indeed by (L9) the expectation of two to the power of this count is at most \(\exp(C l |Q|)\). Use Markov and a polynomial union bound, increasing constants. Thus there are \(O(\log d)\) negative changes.

For every sequence of configurations on these events with \(d\to\infty\), take a weak subsequential limit \(\mu\) of the measures. The same limit holds replacing the small circles by their centers. It is positive and has bounded density by (Tg9) with \(l=\lceil C'd\rceil\). For detail a disk of radius \(s\) is covered by a bounded number of grid squares with sides comparable to \(s\), so its absolute charge divided by \(d\) is at most \(C s^2+C_P\log d/d\) down to the small-circle scale. This gives the density bound by passage to open disks and differentiation. Green potentials converge uniformly on compacts in \(\mathbb H\). Indeed truncate the logarithm at distance \(s\), then use weak convergence on the compact family of truncated kernels. The logarithmic contribution discarded is bounded by \(C s^2(1+|\log s|)+O_P(\log^2 d/d)\) by summing the disk bound over dyadic distance levels down to the tiny circle radius. Here \(O_P\) denotes a deterministic constant depending on the chosen probability power. Below that radius use the exact circle mean \(\log\max(\text{distance to center},\text{radius})\) for the direct logarithm. The reflected logarithm is smooth. This proves uniform convergence to \(U=\Im w-G\mu\ge0\).

The refined bound on each positive margin and (Tg9) imply
\[
                           0\le d\mu/dA\le C U\quad\text{a.e.}
\]
Indeed for any fixed small open disk use a bounded number of dyadic squares as above, with threshold \(2d\sup_{\rm disk} U_d+C\log d\) rounded up and bounded by the already available maximum threshold. Use the centered measures, discard negative changes, take the limit and shrink the disk. Thus \(\Delta U=2\pi\mu\le C' U\) in distributions. The strong minimum principle gives \(U>0\) in the whole open half-plane since \(U/\Im w\to1\) at infinity. The bounded-density potentials have the required local weak regularity, as in the main proof.

This compactness argument gives a uniform positive lower bound on \(U_d\) on the support and the probe compact for all sufficiently large \(d\) on the stated events. Otherwise a subsequence as above and points approaching the minimum would contradict strict positivity of its limit. A negative change is now impossible by its bracket inequality. At the probe the smoothed potential equals the original by separation and the circle mean property, proving (Tg8).

**Growth of the two columns.** At any deterministic base \(a,t\), except with probability \(O(R^{-P})\), the first column \(\Psi e_1\) grows to the right of \(a\) at least by \(e^{c d}\) and the second decays at least by \(e^{-c d}\), relative to their norms at \(a\), for **all** \(d\ge R\). To the left the roles interchange. Indeed this follows for integer distances from (Tg6),(Tg8),(P1), using \(\log\|E\|=O(\log d)\) at both ends with arbitrary polynomial tails, then summing over all integers with increased probability power. Extend by \(\eta\)-Lipschitz continuity of the log column norms, reducing \(c\). This also proves \(P_N(t_0)=x_0+O_{\Pr}(1)\) under (Tg2). Both column terms start with equal norm, so by the reverse triangle inequality beyond \(R\) the norm of \(y\) is at least half that initial single-column norm times \(e^{c d}\). A unit interval at the center has \(\|y\|\) at most a fixed multiple of the initial single-column norm. Use (Tg5) as after (Tg7). In particular no global maximum far away can invalidate the pinned initial position.


## 4. Fluctuations of a Green sum between two space-time points

Take finitely many deterministic endpoints
\[
       (x_j,t_j)=(x_0+n a_{j,N},\,t_0+n\tau_j),\qquad a_{j,N}\to a_j
\]
and a fixed probe \(z\in\mathbb H\). Include the base point as index zero. Use \(F_j\) for the target cumulative at the endpoint in slow coordinates, \(g_j\) for the empirical Green sum in (Tg6). Then the joint limit of
\[
                 \frac{g_j-g_0-L G(F_j-F_0)(z)}{\sqrt n}                \tag{Tg9a}
\]
is centered Gaussian, with covariance for endpoints \(j,k\) equal to
\[
 \int f(w) H_z(w)^2
     \int_{\mathbb R}
           \mathcal I(a_j-s(w)\tau_j,r)\,\mathcal I(a_k-s(w)\tau_k,r)\,dr\,dA(w).
                                                                         \tag{Tg10}
\]
Here \(\mathcal I(a,r)=1_{r<a}-1_{r<0}\), so that an interval of negative length in the oriented notation has the opposite sign. In this section \(F_0\) at the base can be at a nonzero time. This is the endpoint form of the crossing calculation of [mesoscopic.md](mesoscopic.md). We give details for the logarithmically singular probe, since using a law only for smooth spectral tests could miss a tracer inside the gas.

Use the continuous truncated weight \(\psi_m(w)\) given by \(G_z(w)\) with \(|w-z|\) in the denominator truncated below by \(m^{-B}\), where \(B\) is a large fixed constant and \(m\) is \(N\) or \(n\) below. On the support it is bounded by \(C\log m\) and converges in \(L^2\) to \(G_z\). For \(P=p/\eta\) (and similarly for the varying endpoints), the dressed truncated weight is
\[
        \mathcal D\psi_m=\psi_m-(I+G P)^{-1}G(P\psi_m).
\]
The correction converges uniformly as \(m\to\infty\) and the endpoints approach the base. Indeed \(G\) maps \(L^2\) of the compact into continuous functions by the uniform square-integrability and \(L^2\) continuity of its kernel under variation of the probe. The latter follows by truncating the singularity uniformly in \(L^2\). The multipliers converge uniformly and the inverses on continuous functions are uniformly bounded by §2 of the main proof after conjugation by \(\eta\). This defines \(H_z\) in (Tg3). In particular \(\mathcal D\psi_m\) converges in \(L^2\), is \(O(\log m)\) uniformly, and its correction to \(\psi_m\) changes by \(O(n/L)\) between these endpoints.

**For \(n\ge N^{5/6}\)** take \(m=N\). By the area bound with high probability no pole sees the truncation. The target integral error after multiplication by \(L\) is \(O(N^{1-2B})\). Equations (7),(8) of [fluctuations.md](fluctuations.md) give the expansion for each cumulative sum of \(\psi_N\) on maximizing plus labels, to error \(O_{\Pr}(N^{2/5}\log N)=o_{\Pr}(\sqrt n)\). More explicitly, (7) allows these weights by its \(C\log N\) bracketing proof. Passing from corrected to maximizing signs costs at most \(C N^{2/5}\) changes by (8) there. In §4 there the adjoint step uses a bounded function for each \(N\), with sup norm \(O(\log N)\), so the integrated kernel-truncation remainder after multiplication by \(L\) is \(O(N^{1-2B}\log N)\) on taking equally fine or finer internal truncation. We obtain the random term \(Z_N(A_{\psi_N})\) of (1) there. On subtraction of the base term the undressed half cancels. The change of dressing multiplying the old sign term is \(O(n/L)\) per label and contributes \(O(n/L)\) to the variance after scaling by \(\sqrt n\). For the remaining two jumps use the interval overlap argument of §5 there. The displacement of the endpoint \(F_j\) from \(F_0\) is
\[
           (n/L) f(w)\big(a_{j,N}-s(w)\tau_j\big)+O((n/L)^2)
\]
uniformly. Overlap after multiplication by \(L/n\) has a uniformly vanishing error. Products of the dressed weights converge in \(L^1\), giving (Tg10). The fixed-count covariance correction is \(O(n/L)\) by uniform integrability of the weights. The triangular-array central limit theorem applies since \(\log N=o(\sqrt n)\) in this range.

**For \(n\le N^{5/6}\)** use \(m=n\). By (P3) applied from the left anchor of the mesoscopic proof, only labels with margins at most \(C n^2\) at that anchor can occur in the changes, with probability tending to one. The probability of any such label within \(n^{-B}\) of \(z\) is \(O(n^{2-2B})\) by (L9). Thus the empirical differences agree with those of the truncated weight with probability tending to one. The error in the subtracted deterministic term is \(O(n^{1-2B})\).

Choose the anchor offset \(A\) in that proof uniformly for the convergent endpoint offsets. In (M14) use \(\psi_n\). The bracketing in (M10) explicitly includes truncated Green weights of this form. The (M12) error costs \(O_{\Pr}(n^{0.49}\log n)=o_{\Pr}(\sqrt n)\). The adjoint error at (M14) costs at most an additional log factor from the weight bound. Thus the same approximation there by \(Z_j(\mathcal D_j\psi_n)\) holds for changes from the common anchor. For the covariance and central limit step (M7), (M4) already allows arbitrary fixed powers of \(\log(2+n)\) on the weights in the mean estimates. To see that its product-of-probabilities correction stays negligible, the proof of (M4),(M6) gives
\[
       \sum_{q_i\ge\epsilon_{\rm M}} B_i P_i(D)^2
                 = O_{\Pr}(n^2/N+n\gamma_{\rm M}+\log(2+n)).
\]
Here \(\epsilon_{\rm M}=(\log N)^6/N,\ \gamma_{\rm M}=(\log N)^2/\sqrt N\), and \(B_i,P_i(D)\) are the selected mask and crossing probability there. Indeed the squared proxy term costs \(O_{\Pr}(n^2/N)\) and the absolute probability-error sum is \(O_{\Pr}(n\gamma_{\rm M}+\log(2+n))\). This remains \(o_{\Pr}(n)\) after multiplication by \(\log^2 n\) since \(N\ge n^{6/5}\). Conditional Lindeberg holds by \(\log n=o(\sqrt n)\). The rescaled overlap lengths from the common left anchor converge uniformly as in §5 there and the weights converge in \(L^2\). Subtracting the base endpoint at the same anchor gives exactly (Tg10). This proves the endpoint formula in both ranges.

## 5. From a Green fluctuation to a measured position

First (Tg3) is finite by the \(L^2\) assertion in §4. On \(\mathbb H\setminus\{z\}\), extend \(H_z\) by
\[
                         H_z=G_z-G(P H_z).
\]
Here \(P=p/\eta\) vanishes off the support. This solves \((-\Delta+2\pi P)H_z=0\) away from the probe, vanishes at the real line, tends to zero at infinity, and has a positive logarithmic singularity. The correction is continuous also at the singularity. By the maximum principle on punctured half-disks and the strong maximum principle \(H_z>0\) there. In detail the inner circle has positive values for small radius and the possible negative outer boundary values go to zero. The same bound works in the interior by comparison with a negative constant. The coefficient is bounded and nonnegative. The level set \(s(w)=s(z)\) has area zero by the noncriticality in [velocity.md](velocity.md). This proves strict positivity of (Tg3) for a nonzero local density of positive mass.

For the pinned pole, (Tg2),(Tg6),(P1) give \(R(x_0,t_0)=O_{\Pr}(1)\). At time \(t=t_0+n\tau\) take
\[
           x_*=L\bar X(T_0+n\tau/L),\qquad x=x_*+l\sqrt n
\]
for a fixed real \(l\). At these points apply (Tg9a) with limiting offsets \(a_j=s(z)\tau\), by (Tg1). All choices of \(l\) at that time have identical limiting fluctuations, since their pairwise differences have limiting variance zero in (Tg10). Denote the actual (Tg9a) at \(l=0\) by \(Z_{N,\tau}\). Then
\[
     R(x,t)/\sqrt n = u(z)\,l-Z_{N,\tau}+o_{\Pr}(1)                    \tag{Tg11}
\]
jointly for any fixed finite list. Indeed subtract the base and use
\(\eta(x-x_0-v(t-t_0))-LG(F_j-F_0)(z)
 =\eta L[h_j(z)-h_0(z)-v(z)(t-t_0)/L]\).
The trajectory equation cancels at \(l=0\), and \(\eta h_X=u\). The limiting oriented intervals in (Tg10) have length \((s(z)-s(w))\tau\) with sign. Two times of like sign give overlap \(|s(z)-s(w)|\min(|\tau|,|\tau'|)\), while times of opposite sign give zero. Hence \(Z_{N,\tau}/u(z)\) has the finite-dimensional limit in (Tg4).

Here is the passage from fixed probes in space to positions on the whole line. Put \(m_N=Z_{N,\tau}/u(z)\). For any fixed \(K>1\),
\[
  \sup_{|l|\le K}\left|
    \frac{\log\|y(x_*+l\sqrt n,t)\|-C}{\sqrt n}
                   -u(z)|l-m_N|\right|\ \xrightarrow{\Pr}\ 0.            \tag{Tg12}
\]
Indeed at any fixed finite grid of \(l\)'s this is (Tg6),(P1),(Tg11). Both sides of the approximation have fixed Lipschitz bounds in \(l\), so pass to increasingly fine fixed grids. For arbitrarily small probability cost choose \(K\) large enough for \(|m_N|\le K/2\). At \(l=K\) the first column term then exceeds the second exponentially in \(\sqrt n\), with its log norm at least \(C+cK\sqrt n\) by (Tg6),(Tg11). The opposite holds at \(l=-K\). Apply the column growth result of §3 at these two deterministic spatial endpoints with \(R=n^{1/4}\). For outward distances \(d\ge n^{1/4}\), the larger norm grows by at least \(e^{cd}\) and the smaller one decays, giving the corresponding lower bound for \(\|y\|\) with a factor \(1/2\). For shorter distances use the \(\eta\)-Lipschitz log norm.

Fix any small distance \(\delta>0\) in \(l\). On the events above with (Tg12) error less than \(u(z)\delta/4\), the reciprocal square in (Tg5) is exponentially smaller outside \(|l-m_N|<\delta\) than near \(m_N\), in units of \(\sqrt n\). In the denominator one can integrate over a physical interval of unit length near that point, by the log Lipschitz bound. The whole remaining compact range has length \(O(\sqrt n)\) in physical units and the outside tails have exponential decay, also after weighting by the absolute scaled distance. Thus the scaled mean, the stated quantiles and the maximum locations all differ from \(m_N\) by \(o_{\Pr}(1)\). Use a finite union for multiple times and then (Tg10). This proves (Tg4).

The center in (Tg4) satisfies \(L\bar X(T_0+n\tau/L)=x_0+n\tau s(z)+O(n^2/L)\) by the Lipschitz derivatives of the flow, giving the straight-line qualification. These results identify an interior tracer using the complex field and a global pole. Inferring that pole and its eigenfunction from noisy data in a finite aperture is a separate instrument problem. No such inverse stability is required in the preparation or windowed spectrum theorems.


## 6. A functional limit on a symmetric plateau, up to Euler times

Here is the precise regime for the additional numerical test. Suppose the initial state is even in \(X\), invariant under reflection \(\xi\mapsto-\xi\), and constant \(f_*(w)\) for \(|X|\le a\). Take \(X_0=T_0=0,\ z=i\eta\) on the symmetry axis and let \(s_*(w)\) denote the velocity for \(f_*\). Let \(T_*>0\) obey
\[
               T_* \sup_{w\in S}|s_*(w)|<a .
\]
Then (Tg4) holds with \(n=L\) and \(\bar X(T)=0\) throughout \([-T_*,T_*]\). For the mean position and fixed interior quantiles it holds in \(C([-T_*,T_*])\). The variance divided by \(L\) tends to \(\sigma_z^2 |T|\) at each fixed \(T\), and in fact all joint polynomial moments converge. The upper limit on \(T_*\) ensures a margin before any influence of the edge of the plateau.

**Proof.** Uniformly on a fixed tube about \(X=0\), at these times,
\[
 F(X,T,w)=m(w)/2+f_*(w)(X-s_*(w)T).
\]
Indeed \(h(X,T,w)-v(w)T=(1-K f_*)(w)(X-s_*(w)T)\) under the proposed solution by the speed equation. The corresponding launch position lies inside the plateau. Thus (3) holds and gives the formula by uniqueness. All dressed weights are time-independent there, \(s_*(z)=0\) by symmetry, and the trajectory at the center is stationary. The weights \(H_z\) are even under horizontal reflection.

Define the empirical process
\[
 Z_L(T)=L^{-1/2}\sum_{i=1}^N H_z(z_i)
       \left[1_{\{m_i(r_i-1/2)<-f_{*,i}s_{*,i}T\}}
                         -1_{\{r_i<1/2\}}\right],                       \tag{Tg13}
\]
using the conditional quantile variables and \(m_i=m(z_i),\ f_{*,i}=f_*(z_i),\ s_{*,i}=s_*(z_i)\). Its mean is zero and it is the sum of independent one-jump contributions, ignoring labels that never jump. On each side of time zero the sign of a jump is symmetric and independent of its time and magnitude by reflection. More precisely, reflection of \(z_i\) and replacement of \(r_i\) by \(1-r_i\) leave the crossing time and \(H_z(z_i)\) fixed and reverse the direction. Coincidences with a specified time have probability zero. The location of the jump conditional on \(w\) has density \(f_*(w)|s_*(w)|/m(w)\) on the observation interval, with the remaining probability assigned to no jump there. Hence covariance per unit time is \(\int H_z^2 f_*|s_*|\,dA\) with independent-in-the-limit increments on disjoint intervals. The fixed-number covariance correction vanishes because jump means vanish separately. The ordinary independent-vector central limit theorem proves finite-dimensional convergence to this multiple of two-sided Brownian motion.

For tightness, on any interval of width \(d\), conditional on crossing times and magnitudes, ordered jump sums are a martingale of independent symmetric signs. For positive and negative halves one may order toward increasing \(T\) and use increments from the left endpoint. The fourth-moment maximal inequality and expansion of the fourth moment give
\[
          \mathbb E\sup_{T\text{ in interval}}
                    |Z_L(T)-Z_L(T_{\rm left})|^4\le C(d^2+d/L).
\]
Indeed the conditional fourth moment is at most three times the squared sum of the squared jump magnitudes, whose expectation obeys the stated bound using \(\int H_z^4 f_*|s_*|<\infty\). This also works for any convention at the jumps, since almost surely no distinct jumps coincide. Summation on a grid of intervals of length \(d\) and then \(d\downarrow0\) gives asymptotic uniform equicontinuity in probability. The maximum jump tends to zero, so one may equivalently use continuous linear interpolation. The same argument on the whole interval at every even moment order gives bounded moments of the supremum, since \(H_z\) has at most a logarithmic singularity.

For detail in passing to the **entire path** of the bound state, for \(|x|\le C_1\sqrt L\log^2 L\) we have
\[
      \log\|y(x,LT)\|-C
                =|u(z)x-\sqrt L Z_L(T)|+O(N^{2/5}\log^2 N)               \tag{Tg14}
\]
uniformly in this strip and in \(|T|\le T_*\), with failure probability \(O(N^{-P})\) for any requested \(P\). Here \(C\) is the realization-dependent constant of (Tg6). Use a grid of physical spacing at most \(N^{-4}\) in space and time. On the grid use the large-\(n\) expansion in §4 with truncation at \(N^{-B}\) and the union bound. The high-probability estimate preceding (Tg10) for cumulative sums follows there from the arbitrarily high polynomial bounds (7),(8) of [fluctuations.md](fluctuations.md), valid for any deterministic endpoint in these compacts. After subtraction at \((0,0)\), the only stochastic term in the expansion of \(g(x,LT)-g(0,0)\) is the centered empirical jump weighted by the common dressed truncation. The fixed correction \(\psi/2-\mathcal D\psi/2\) cancels. Replacing that weight by \(H_z\) costs \(o(1)\) in the unscaled sum and centering for \(B\) large enough. Indeed no sample sees the direct truncation on this event, its integrated error is \(O(N^{-2B})\), and the correction changes uniformly by \(O(N^{-B})\) by the \(L^2\) bound of §4. Replacing \(x\) by zero in the centered jump costs \(O(N^{1/4}\log^4 N)\) by Bernstein on the grid. Use the truncated weights of size \(O(\log N)\), since the change concerns an interval in \(m r\) of length at most \(C|x|/L\), with total variance at most \(C\sqrt L\log^4 L\). The continuum part gives exactly \(u(z)x\) in \(R\). Use (P1) and (Tg2),(Tg6) at grid points. Off the grid the Lax derivative bounds following (Tg7) suffice for \(\log\|y\|\). The crossing times of (Tg13) in physical units have bounded total expected count per unit time, with binomial tails by independence. In each mesh time interval there are at most \(C_P\log N\) jumps of unscaled size at most \(C_P\log N\), simultaneously with the stated probability, by elementary exponential bounds and a union bound. This proves (Tg14).

Uniformly in these times, \(\sqrt L\sup|Z_L|\le C_P\sqrt L\log N\) with the same probability by Bernstein on that grid and the same jump argument. Beyond the strip (Tg7) with the pinning estimate implies
\(\log\|y\|-C\ge c|x|\) by choosing \(C_1\) large, also using the large-space tails there. Thus the reciprocal square and its moments outside a sufficiently large multiple of \(N^{2/5}\log^2 N\) about \(\sqrt L Z_L(T)/u(z)\) are exponentially small relative to its integral near that center, uniformly in time. This follows by the same unit-interval lower bound as in §5. The positions are within \(O(N^{2/5}\log^2 N)\) of that center with the prescribed probability. Their means and interior quantiles are continuous in time by strict positivity and the tails of (Tg5) for each finite realization. The uniform approximation and equicontinuity prove the distributional assertion.

For convergence of moments the exceptional sets are harmless. In fact the absolute positions are always at most \(C'(1+N+g_{\rm all})\) on this time range, for fixed quantile if used. At \((0,0)\), \(\|D\|\le1,\ s_{\min}(D)\ge e^{-g_{\rm all}}\), so (Tg2) bounds \(|\log|b||\le g_{\rm all}\). The same matrix inequalities at any time give \(\log\|y\|\le C'(1+N+g_{\rm all})\) on \(|x|\le1\), and \(\log\|y\|\ge\eta|x|-C'(1+N+g_{\rm all})\) everywhere. The unit-interval comparison proves the bound. Since \(g_{\rm all}\) has \(j\)-th moment \(O(N^j)\) for each \(j\), Cauchy–Schwarz with arbitrarily high polynomial probability and the bounds for \(Z_L\) prove uniform integrability to every fixed power. This proves the variance and moments claim.


## 7. Numerical test of the plateau result

**Target and control.** Use the three normalized spectral patches of [the first certificate](certificate/README.md), with constant populations \(0.075,0.090,0.075\) times a common spatial cap of half-width 2.5 and flat radius 2.15. Here \(M=4.65\cdot0.24=1.116,\ L=N/M\). Add a single tagged pole at \(i\) pinned at \((0,0)\) by (Tg2), uniform independent phase. The middle patch has positive areal density at the very point of insertion. The pole is almost surely distinct. The same launch rule is used for all \(N\) background poles. There is no left-right drift by symmetry.

The time range \([-N/8,N/8]\) is strictly within the plateau theorem. For a probe on any patch the same-patch Green mean is at most \(\log(2.4/0.2)+11/12\), by the circular calculation of the first certificate. Any other patch contributes at most \(\log(2.5/0.3)\) per unit population, using the distances to the center and its image. Hence
\[
              \max K f_*\le
   [0.09(\log12+11/12)+0.15\log(25/3)]/0.8 < 0.781 .
\]
For positive real part, \(0<t=-s/4\le \Re z/(1-Kf_*)\) by the quarter-plane proof of §4 of [invisible.md](invisible.md) and positivity of the reflected difference of Green kernels. That proof uses only bounded forcing and symmetry here. Reflect for negative real parts. Thus \(\max |s|<12.8\) on the support and \(12.8 M/8<2.15\).

**Numerical prediction.** [tag.py](code/tag.py) uses the radial-angular rule of [targets.py](code/targets.py), with diagonal correction for constant data on each patch. With \(u=\eta-Gf_*\) evaluated by the exact radial formula, solve two linear systems with the same matrix \(I+G(f_*/u)\) for \(u s\) and \(H_i\), using right sides \(\eta v\) and \(G_i\). Integrate (Tg3) by the same quadrature. Angular orders are even, and the singular probe is the center of a patch, away from all quadrature nodes. The variance rates for radial and angular orders \(8,24\), \(12,36\), \(18,54\) and \(24,72\) are \(1.02566,1.02704,1.02831,1.02783\). Use **1.028** as a numerical prediction, with the entire spread of about 0.003 as a mesh diagnostic. This is not a certified quadrature tolerance. In the last calculation the control using \(v,G_i,\eta\) throughout in place of \(s,H_i,u\) gives **0.781**. Keeping \(s,u\) but omitting dressing of \(G_i\) gives **4.283**. Free transport with no collisions gives zero. See [tag_prediction.json](results/tag_prediction.json). This design has a stationary mean; the test is the variance, independently computed before the ensemble.

**Measurements.** Use times \(-N/8,-N/16,0,N/16,N/8\). The generator in [tag.cpp](code/tag.cpp) extends the residue solver of [field.cpp](code/field.cpp). It computes the four entries of \(E\) from (L8) at \(i\), the signed log and phase of the two scalar Blaschke factors' ratio, and hence \(y\) up to a scalar, tracking its log norm. It adds \(4(P_y)_{12}\) to the background to produce the new field. Independently of the direct position measurement the code computes (Tg5) up to normalization. The main grid has spacing \(1/16\) on \([-84,84]\), cutoff 36. The first 32 backgrounds are repeated on \([-120,120]\) at \(1/28\), cutoff 46. On the first four fine repeats at each size the complete field is also checked on an integer grid by adding the pole to the list and solving a single enlarged residue problem at cutoff 52.

The direct receiver has only the new complex samples, grid and the prescribed \(z=i\). It starts a column \(e_1\) at the left edge and a column \(e_2\) at the right edge, propagates them inward under the spatial Lax equation across the whole interval and records their log norms and unit directions. It matches them where the absolute determinant of the two unit directions is smallest. Reference both log norms to zero at that location and splice the left and right pieces. Twice the resulting function estimates the log probability density up to normalization. Exponentiate after subtracting the maximum and use the discrete normalized mean position. The matching rule does not use the known location or trajectory. It can fail if detuning or mode mixing produces a spurious alignment. Comparisons with (Tg5) use **all** draws, without rejecting any based on the mismatch or other criteria.

In the higher-order receiver each one-step potential is interpolated from 16 consecutive samples, centered in the interior. If \(u\) parameterizes a step from 0 to 1, the potential polynomial is \(\sum r_j u^j\) and \(h\) is the signed step. Write \(a_k,b_k\) for the series of the two components. At \(z=i\), the coefficients through degree 22 are generated by
\[
   (k+1)(a_{k+1},b_{k+1}) =
      h\left[(a_k,-b_k)+\sum_{j=0}^{\min(k,15)}
          (r_j b_{k-j},-\bar r_j a_{k-j})\right].
\]
Sum at 1 and renormalize. Controls are this method at half density on the same aperture and the fourth-order symmetric step used in the direct spectral experiment, here run from both ends. The fourth-order approach was tried first at density 12 on \([-80,80]\) on the first draw. At half that density it could miss the tracer completely. This motivated the higher-order method. The examples used during development are included at index 0. The two high-resolution files [512](results/tag_example_512_0.npz) and [1,024](results/tag_example_1024_0.npz) contain the actual fields and both log densities (up to additive constants).


**Numerical results.** Let \(t=N/8\), \(P_j\) the direct mean position at \(jt/2\). The main statistic was fixed before computing ensemble summaries. Report the mean of \((P_{-2}^2+P_2^2)/(2t)\) and its estimated standard error across 512 independent backgrounds. Each alternative uses the same 512 backgrounds. In particular the increments column first averages the four squared adjacent displacements divided by \(t/2\) **within** each background. Subtracting \(P_0\) means computing the main statistic relative to the observed initial centroid.

| Background poles | Main rate | Half-time rate | Increments | Subtracting \(P_0\) |
|---:|---:|---:|---:|---:|
| 512 | 1.026 ± 0.050 | 1.114 ± 0.050 | 0.964 ± 0.032 | 0.991 ± 0.048 |
| 1,024 | 1.092 ± 0.053 | 1.069 ± 0.049 | 0.984 ± 0.034 | 1.077 ± 0.053 |

The main rates are within 1.3 estimated standard errors of the prediction 1.028 and more than 4.8 above the uncorrected value 0.781 in these units. The squared pinned offset itself has sample mean \(1.24\pm0.13\) and \(1.96\pm0.32\), respectively, in physical squared length units. Centering by the measured offset tests sensitivity to its finite size. These diagnostics are correlated within each size. None extrapolates a finite-size bias or tests an entire path law.

The table below uses absolute position differences on all 2,560 observations per size for each production receiver, against the dressing density calculation on the same grid. The last column compares the production and enlarged-aperture, refined direct results on the first 160 observations.

| \(N\) | Taylor maximum | Taylor RMS | Half-density maximum | Fourth-order maximum | Fourth-order errors above 1 | Refinement maximum |
|---:|---:|---:|---:|---:|---:|---:|
| 512 | \(6.81\,10^{-7}\) | \(1.43\,10^{-8}\) | 0.00302 | 48.96 | 8 | \(2.06\,10^{-8}\) |
| 1,024 | \(1.19\,10^{-7}\) | \(2.95\,10^{-9}\) | 0.000473 | 42.53 | 4 | \(8.34\,10^{-9}\) |

The largest fraction of the normalized shooting mass in the last five units on either side combined was below \(2.34\,10^{-15}\). The integer-grid checks with the enlarged pole list gave maximum absolute field discrepancies below \(5.3\,10^{-13}\). Together with the aperture repeats these are consistency checks. They do not give rigorous bounds on the full-line errors. The receiver here uses the exact prescribed tracer frequency and no added hardware noise. In particular its performance should not be inferred for a detuned tracer. Reproduce with [tag.py](code/tag.py), actions `prediction` and `run`, then [tagstats.py](code/tagstats.py). See [tag_summary.json](results/tag_summary.json), including the individual-size moment, covariance and position-convention diagnostics.

