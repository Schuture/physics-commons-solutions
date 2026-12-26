# Thermodynamic limit with prescribed spin fractions

**Proved (written argument).** For every fixed \(\rho>0\), write \(e_\Omega(N,j)\) for the ground energy per particle with exactly \(j\) up and \(N-j\) down electrons, with the unscaled interaction in the question, in a Dirichlet cube or ball \(\Omega\) of volume \(N/\rho\). Define \(p=j/N\), so \(\zeta=2p-1\). I obtain a finite function \(e_\rho(p)\) on \([0,1]\) such that
\[
 \lim_{N\to\infty}\ \max_{0\le j\le N}
       |e_\Omega(N,j)-e_\rho(j/N)|=0
 \tag{Z1}
\]
for either shape, with the same limit function. It is convex, symmetric under \(p\mapsto1-p\), and Hölder continuous. A finite-size estimate used in the proof, for \(0\le j,j'\le N\), is
\[
 |e_\Omega(N,j)-e_\Omega(N,j')|\le C_\rho
             \left(\frac{|j-j'|}{N}\right)^{1/27}.
 \tag{Z2}
\]
No attempt is made to optimize this exponent. Thus all the box upper and lower limits of [SPIN.md](SPIN.md) and [UNIFORM.md](UNIFORM.md) agree at each density, including along sequences with one spin count subextensive. The constant in (Z2) may depend on the density. It is **not** used to infer the uniform asymptotic error in (W2).

I use and adapt the packing argument of [Chen, Ma and Zhao (CMZ), Proposition A.1, Lemma A.2 and (44)–(46)](https://arxiv.org/pdf/2612.34140). In particular the use of random small packets for uncovered volume and the rotation of neutral balls come from that proof. To prove (Z2) we need to place packets in an already occupied region. We first take out the electrons whose spin is to be changed, retaining the conditional wave function of the others. We then create empty balls by a radial change of variables in **that wave function**. Randomizing the centers controls the kinetic cost even where the initial density is large. To estimate the long-distance part of the resulting energy change we use the Coulomb field of the difference of two configurations. Summing the absolute changes over isolated pairs at large distances would be too expensive.

## Z1. Elementary estimates for both shapes

Work at fixed density, absorbing its dependence in constants. The half-side or radius of a concentric homothetic copy of either shape will be called its size. Take size \(R\ge1\) for the original region except where otherwise indicated. We use \(H=T+V\) for the form including the background. All bounds on forms below for a probability mixture are bounds on their averages.

Use the split at parameter 1 in CMZ, Lemma A.2, and write
\[
 l(r)=\operatorname{erf}(r)/r,\quad w(r)=\operatorname{erfc}(r)/r,\quad
 F_l(\sigma)=\iint l(|x-y|)\,d\sigma(x)d\sigma(y).
\]
Let \(\mu\) be the counting measure of a particle configuration and \(b\) a nonnegative background of mass \(N\) with density bounded by a fixed constant. Then
\[
 V=\tfrac12 F_l(\mu-b)-N/\sqrt\pi
  +\sum_{i<j} w(|x_i-x_j|)
  -\sum_i(w*b)(x_i)+\tfrac12\int (w*b)\,db .
 \tag{Z3}
\]
The form \(F_l\) is nonnegative with Fourier multiplier \(4\pi |q|^{-2}e^{-|q|^2/4}\). The last two terms together have absolute value at most \(C N\), since \(\int w=\pi\). Thus for a state or mixture with \(H\le C_0 N\), each of the kinetic energy, expected squared field \(F_l\), and expected short-range pair sum is at most \(C N\), with constants also depending on \(C_0\). The same field and short-range assertions hold if only the expected \(V\) is bounded above by \(C_0N\).

Tile space by half-open unit cubes indexed by \(\mathbb Z^3\). Write \(n_\lambda\) for the counts of a configuration in them. Since \(w\) is bounded below by a positive constant at distances at most \(\sqrt3\),
\[
 \mathbb E\sum_\lambda n_\lambda^2\le C N,\qquad
 \mathbb E\sum_{i,j} e^{-c|x_i-x_j|^2}\le C_c N
 \quad (c>0).
 \tag{Z4}
\]
The second bound follows by \(2n_\lambda n_\nu\le n_\lambda^2+n_\nu^2\) and summability over \(\nu-\lambda\). The same bound holds for counts of ordered pairs in any fixed distance range by increasing the constant. For configurations in which every point has moved by at most one these conclusions continue to hold, by the fixed enlargement of each unit cube or Gaussian weight.

We use the following estimate for the background. Write \(b_1=\rho{\bf1}_\Omega\,dx\) and let \(b_u\) be its image under \(x\mapsto ux\) about the center, for \(1/2\le u\le1\). If \(R(1-u)=a\le1\), then
\[
 F_l(b_1-b_u)\le C a^2 N,\qquad
 \|w*(b_1-b_u)\|_\infty\le C a .
 \tag{Z5}
\]
The first inequality holds also for the full Coulomb form. Indeed \(b_u-b_1=\operatorname{div} \int_u^1 b_v(x)x/v\,dv\), in coordinates centered at zero, by differentiating against test functions. The vector has \(L^2\) norm at most \(C(1-u)R\sqrt N\). Apply the Fourier divergence inequality as in Step 3 of CMZ's proof of Proposition A.1. For the second inequality, the density change on \(u\Omega\) is at most \(C a/R\) and the rest is bounded on a layer of width \(a\). The cube layer lies in six slabs of this width. On a plane the integral of \(w\) translated by any vector is bounded by \(2\pi\int_0^\infty \operatorname{erfc}(t)\,dt\), by decay in the normal distance. For the ball layer, a sphere meets a ball of radius \(d\) in area at most \(C d^2\) by the elementary cap formula, uniformly in both centers and radii. Integrating on each sphere on dyadic annuli bounds the surface integral of \(w\) by a constant, using \(\sum_{d\ {\rm dyadic}}d\,\operatorname{erfc}(d)<\infty\). Integrating through the layer proves (Z5).

It follows that contracting an \(H\le C_0N\) trial with uniform background by \(u\) and restoring \(b_1\) increases the energy by at most \(C a N\). Indeed, with the contracted background use the kinetic and electrostatic scaling factors \(u^{-2},u^{-1}\) and the bounds from (Z3). In changing the background, Cauchy–Schwarz for \(F_l\) and (Z5) give the estimate for the field. For the short-range terms use (Z5) against the point charges and against \(b_1+b_u\) for the background quadratic term. This proof also applies to a trial supported slightly beyond \(\Omega\) before contraction, if its background was \(b_1\).

We record a uniform upper bound \(e_\Omega(N,j)\le C_\rho\) for all populations. One can use the empty packing in Step 4 of CMZ with **single** electrons in place of pairs. Here are details that will also apply in Z4. Choose \(N\) independent centers with law \(b_1/N\), and a fixed clearance \(0<h\le1/4\). Take smooth normalized radial packets, one per particle, in disjoint balls about these centers, with radii given by
\[
 r_i^{-2}=h^{-2}+16\sum_{j\ne i}
           {\bf1}_{|Y_i-Y_j|<4h}|Y_i-Y_j|^{-2}.
\]
Thus \(r_i\le h\), \(r_i\le |Y_i-Y_j|/4\). The expected sum of inverse squared radii is at most \(C N(h^{-2}+\rho h)\) by integrating \(|x|^{-2}\) on the ball of radius \(4h\). This controls kinetic energy by scaling a single fixed packet. Use any desired spins, antisymmetrizing inside each spin. The distinct-particle interaction of packets is their point interaction by Newton's formula (the spherical mean at offset \(r\) for mass on a sphere of radius \(s\) is \(1/\max(r,s)\), by integration in the polar cosine). The attraction to the background changes by at most \(C\rho h^2\) per particle, by that same formula and integration up to distance \(h\). The expected point energy with background is nonpositive since the independent positions have total mean density \(b_1\) and no point diagonals are counted. Contract the state and background to place the state inside \(\Omega\), with \(u=R/(R+2h)\), and use (Z5). Taking fixed \(h\) proves the uniform upper bound. The lower bound \(-C_\rho\) follows from (Z3). For the finitely many sizes \(R<1\) at fixed density all sector energies are finite by smooth disjoint trials and (Z3), so the constants can be increased to include them.

## Z2. Moving particles to a new spin sector

Fix \(k=|j-j'|>0\). Set
\[
 s=\tfrac18(k/N)^{1/27},\qquad h=s^4 .
 \tag{Z6}
\]
We prove the upper estimate on \(e_\Omega(N,j')-e_\Omega(N,j)\). The reverse follows by swapping the spin counts. For \(R<1\) enlarge the constants as above. Use a normalized smooth compactly supported near-minimizer in sector \(j\), with energy at most \(C N\) by Z1. Such trials suffice by the form-core argument of Section 1 of the notes. Contract first by \(u=1-3s/R\), restoring \(b_1\) at cost \(O(sN)\) by (Z5). The resulting configuration is at least \(3s\) from the boundary. All bounds of (Z4) apply to it.

Single out \(k\) labels of the spin to be decreased. Denote their positions by \(y=(y_i)_{i=1}^k\), and the remaining positions by \(x\). Sample the \(y\)'s using their marginal probability density and, given \(y\), take the normalized conditional wave function of \(x\). Ignore the null set where the marginal density vanishes. The conditional wave function is antisymmetric within each remaining spin. The expectation of its kinetic energy is the original kinetic form in just those coordinates, since the normalization depends only on \(y\). With no remaining labels this is the vacuum state. We will build a normalized trial for each choice in this mixture. The point energies averaged with the conditional squared modulus and the marginal are exactly those in (Z3).

Independently given \(y\) choose \(Y_i\) uniformly in \(B(y_i,s)\). Think of the removed electrons for now as point charges at \(Y_i\). The expected change in \(V\) on replacing \(y\) by \(Y\) is at most \(C\rho k s^2\). Indeed averaging in either point only decreases the pair repulsion by the spherical mean formula. The loss in attraction at one center is at most \(\int_{|z|<s}\rho |z|^{-1}\,dz\). Consequently the field and short-range estimates of (Z3) apply on average also to \((x,Y)\).

Given \(y,Y\), let
\[
 m_i=\#\{j: |y_i-y_j|\le4\},\qquad
 r_i^{-2}=h^{-2}m_i^{2/3}
       +16\sum_{j\ne i}{\bf1}_{|Y_i-Y_j|<4h}|Y_i-Y_j|^{-2}.
 \tag{Z7}
\]
Each \(m_i\) includes \(i\), the points \(Y_i\) are distinct almost surely, and \(r_i\le h m_i^{-1/3}\), \(r_i\le|Y_i-Y_j|/4\) for \(j\ne i\). Then
\[
 \mathbb E\sum_i r_i^{-2}
    \le C N\left[h^{-2}(k/N)^{1/3}+h/s^3\right].
 \tag{Z8}
\]
Indeed \(\mathbb E\sum_i m_i\le C N\) by (Z4), and \(\sum_i m_i^{2/3}\le k^{1/3}(\sum_i m_i)^{2/3}\). For the second term in (Z7) only \(|y_i-y_j|\le4\) can contribute and the conditional density of \(Y_i\) is bounded by \(C s^{-3}\), even with \(Y_j\) fixed. Integrating up to \(4h\) proves (Z8).

Two more estimates are uniform in the fixed remaining position \(x_0\) at fixed \(y\). Denote conditional expectation in \(Y\) by \(\mathbb E_Y\), and put \(m(x_0)=\#\{i:|x_0-y_i|\le1\}\). Then
\[
 \begin{split}
 {\mathbb P}_Y\{x_0\in\cup_i B(Y_i,r_i)\}&\le C h^3/s^3,\\
 \mathbb E_Y\sum_i
    \frac{{\bf1}_{|x_0-Y_i|<r_i}}{|x_0-Y_i|^2}
          &\le C(h/s^3)m(x_0)^{2/3}.
 \end{split}\tag{Z9}
\]
Only these \(m(x_0)\) indices can contribute. When \(m(x_0)>0\), for every contributing index \(m_i\ge m(x_0)\) by the triangle inequality. Enlarge the radii to \(h m(x_0)^{-1/3}\) and integrate with density bounded by \(C s^{-3}\). This gives the two bounds. The use of \(m_i\) in (Z7) avoids a high local particle number multiplying the gradient cost below.

### Z2.1 A map into the punctured region

Inside each \(B(Y_i,r_i)\) send the radial coordinate \(0<t\le r_i\) to
\[
 f_i(t)=t+\frac{r_i}4(1-t/r_i)^2 ,
\]
preserving the direction. Use identity everywhere else. Denote the resulting map off the centers by \(\Phi\). It displaces points by at most \(h/4\) and leaves the balls of radii \(r_i/4\) empty. Its inverse on the range extends by the constant \(Y_i\) in each inner ball. This extension is globally 2-Lipschitz. Indeed the inverse eigenvalues are \(1/f_i'(t)\le2\) and \(t/f_i(t)\le1\) on the radial and angular spaces, the map is continuous at the joins, and one may integrate along any segment, splitting at the finitely many boundary crossings. In particular
\[
 |\Phi(x_1)-\Phi(x_2)|\ge |x_1-x_2|/2,\qquad
 |\Phi(x_1)-Y_i|\ge |x_1-Y_i|/2 .
 \tag{Z10}
\]

Use the one-body isometry sending \(v(x_0)\) to \(J(x_0)^{-1/2}v(x_0)\) at \(\Phi(x_0)\), extended by zero in the empty balls, with Jacobian \(J=f_i'(t)(f_i(t)/t)^2\) inside a ball. At its outer boundary \(J=1\). At the inner boundary of the image \(J^{-1/2}\) vanishes linearly in \(t\). Thus the traces match for a smooth input, including with zero inside. In the ball \(|\nabla\log J|\le C/t\) by differentiation, \(f_i'\ge1/2\), and the squared gradient integral after the change of variables is bounded there by
\[
 C\int_{|x_0-Y_i|<r_i}
       (|\nabla v(x_0)|^2+|x_0-Y_i|^{-2}|v(x_0)|^2)\,dx_0 .
\]
This follows by applying the derivative of the inverse to \(\nabla v-v\nabla\log J/2\), with the volume Jacobians canceled. The integral is finite, and matching traces give a Sobolev function across the joins.

Apply this same isometry in each remaining coordinate of the conditional wave function. It preserves the spin symmetries and its squared modulus pushes forward the joint position distribution exactly. For each derivative all factors in the other coordinates cancel in its integral. Using (Z9), the increase in the averaged kinetic energy is at most
\[
 C(h^3/s^3)\, \mathbb E T_{\rm rem}
 + C(h/s^3)\,\mathbb E\sum_{x_i\ {\rm remaining}} m(x_i)^{2/3}
 \ \le C(h/s^3) N .
 \tag{Z11}
\]
Indeed the first probability in (Z9) is uniform and independent of the conditional derivative at fixed \(y,x\), and \(m^{2/3}\le m\) for nonnegative integers, so (Z4) applies. All supports are inside \(\Omega\).


## Z3. Field cost of the map and reintroduction of the particles

We compare \(V\) at \((\Phi(x),Y)\) and \((x,Y)\) with the same background \(b_1\). For a point configuration \(X\) and displacements \(v_i\) of length at most \(h\le1\), let \(\sigma=\sum_i(\delta_{X_i+v_i}-\delta_{X_i})\). Then
\[
 F_l(\sigma)\le C h^2\sum_{i,j} e^{-c |X_i-X_j|^2}.
 \tag{Z12}
\]
Indeed the Fourier transform is \(-i q\) dotted with the transform of \(\sum_i v_i\int_0^1\delta_{X_i+t v_i}\,dt\). Bound the modulus squared by \(|q|^2\) times the squared norm of that vector transform. The remaining multiplier \(4\pi e^{-|q|^2/4}\) has a positive Gaussian kernel, giving (Z12) by expansion and \(|v_i|\le h\). Apply (Z12) to the moves by \(\Phi\), using zero moves for \(Y\). This costs \(C h^2 N\) in expectation by (Z4). The field before the moves costs \(O(N)\) by (Z3) after the averaging over \(Y\). Thus by Cauchy–Schwarz the change of the field term in (Z3) is \(O(h N)\) in expectation.

The short-range attraction changes by at most \(C h N\), since \(\|\nabla w\|_1<\infty\) (the derivative has order \(r^{-2}\) at zero and Gaussian decay at infinity). For the short-range pair sum use (Z10). For two remaining particles at \(x_i,x_j\) the increase is at most
\[
 {\bf1}_{\{\text{at least one moved}\}}\, w(|x_i-x_j|/2).
\]
The probability of this event at fixed \(y,x\) is bounded by \(C h^3/s^3\). The expectation of the sum of the weights \(w(|x_i-x_j|/2)\) is \(O(N)\) by splitting at distance 1. Up to this distance use \(Cw(|x_i-x_j|)\) in the original state and above 1 use \(C e^{-c|x_i-x_j|^2}\), with (Z3) and (Z4). For a pair \(x_i,Y_j\), at fixed \(y,x\),
\[
 \begin{split}
 &\mathbb E_Y\big[{\bf1}_{\{\Phi(x_i)\ne x_i\}}w(|x_i-Y_j|/2)\big]\\
 &\hspace{8mm}\le C(h/s)^{3/2}
       (\mathbb E_Y w(|x_i-Y_j|/2)^2)^{1/2}
 \le C h^{3/2}s^{-3}e^{-c|x_i-y_j|^2}.
 \end{split}
\]
For the last bound integrate the square with density \(C s^{-3}\). It is locally integrable and decays as a Gaussian beyond distance 1. This application of Cauchy–Schwarz allows dependence of the moving event on \(Y_j\). Summation again costs at most \(C N\) for the Gaussian weights. Pairs of centers have no change in this step. This proves that the total electrostatic increase in moving the remaining particles is at most \(C N(h+h^{3/2}/s^3)\) in expectation.

Place a smooth radial one-electron packet of the new spin inside \(B(Y_i,r_i/8)\) for each \(i\) by dilation of a single compactly supported packet. Use the antisymmetrized product with the transformed conditional wave function, normalized. Disjoint supports of the new packets from one another and from each coordinate support of the transformed wave function give additivity of kinetic energies and the ordinary product rule for distinct-part pair densities, by expansion of the antisymmetrizer. In particular these are admissible normalized states in exactly the new sector. The expected kinetic cost of the packets is bounded by (Z8). Their interactions with one another and with the transformed particles are exactly the point interactions by the spherical mean formula. The background correction is at most \(C k h^2\), as for the initial jitter.

All integrals of nonnegative costs above are finite by the stated bounds. Conditioning and averaging are therefore justified by Tonelli's theorem applied to the separate nonnegative terms. Alternatively all maps on the positions are explicit measurable functions off the null sets of coincident centers or vanishing conditional norm. Only the energy inequalities for the resulting states are needed. Each such energy bounds the ground energy in its own sector from above. Using (Z8), (Z11) and the electrostatic estimates gives the variational cost per electron, up to the initial near-minimizer error,
\[
 C_\rho\left[
 s + s^2 + h^{-2}(k/N)^{1/3} + h/s^3
       +h+h^{3/2}/s^3+h^2\right]\le C'_\rho(k/N)^{1/27}
\]
by (Z6). In fact \((k/N)^{1/3}=(8s)^9\). Sending the near-minimizer error to zero proves (Z2).

## Z4. The packing comparison with freely specified spins

For precision we give the variant of CMZ (45) used below. In a target cube or ball of size \(R\ge1\) and total particle number \(N\), take a finite packing by disjoint closed neutral balls of sizes \(\ge1\) and at most one neutral cube of half-side \(\ge1\), all with density \(\rho\) and integer populations. Let each carry a trial of energy at most \(M\ge0\) **per particle**, with actual trial energies \(H_i\) in total for the tiles. The uncovered volume corresponds to \(m\) particles where \(m\) is a nonnegative integer. Give these any prescribed spins. Write \(j\) for the sum of all resulting up counts. For any \(0<h\le1/4\), if \(h^{-2}m\le N\), then
\[
 N e_\Omega(N,j)\le \sum_i H_i+C_\rho h^{-2}m
                 +C_{\rho,M}(h+h^{2/3})N .
 \tag{Z13}
\]
For this part \(h\) is a separate clearance parameter.

Contract every tile of size \(r\) by \(1-h/r\), with its background. This increases energy by at most \(C_{\rho,M}hN\) in all by (Z3) and scaling, and leaves a clearance \(h\). For the \(m\) missing particles use the independent radial packet prescription at the end of Z1, with \(b_f/m\) for the center law, where \(b_f\) is the original uncovered background. If \(m=0\) skip this step. The kinetic calculation costs at most \(C_\rho h^{-2}m\) since \(b_f\le\rho\) in density. The attraction comparison and the expected point energy with \(b_f\) are the same as there. The packets lie in the \(h\)-neighborhood of the uncovered region and are disjoint from the contracted tiles, with touching boundaries immaterial. In particular each is exterior to the contracted cube if present. Its interaction with the cube's signed charge is that of its center, exactly canceling in expectation the interaction of \(b_f\) with this charge after summation. Join in the contracted balls with independent uniform rotations, preserving their spin populations. The mean signed potential of a neutral rotated ball vanishes everywhere outside, by the same spherical mean formula. Hence all remaining cross terms vanish in expectation. These are precisely the joins of CMZ, Proposition A.1, Step 2, with one-particle packets and independent spin counts. The energy estimate uses disjoint-support antisymmetrization as in Z3.

There is thus a trial, up to arbitrarily small tolerance, with energy at most
\(\sum_i H_i+C_\rho h^{-2}m+C_{\rho,M}hN\),
on the packed background consisting of the contracted backgrounds and \(b_f\), of density at most \(8\rho\). The trial is supported in the shape of size \(R+h\). The full Coulomb field of the difference of this background from \(b_1\) costs at most \(C_\rho h^2N\) by (Z5) for the full Coulomb form in each tile, since the vector fields with the prescribed divergences have disjoint supports. Equivalently, Newton's formula eliminates all cross terms between these differences. Contract the trial and background by \(R/(R+2h)\) so the trial is strictly interior, at further cost \(C_{\rho,M} h N\) by (Z3), the cap on \(m\) and scaling. The full field of the new background difference from \(b_1\) still costs at most \(C_\rho h^2 N\) by scaling and (Z5) on the target. The background densities are now at most \(64\rho\). Apply CMZ, Lemma A.2(ii), (44), with \(\delta=h,\ U=h^{-1/3}\) to restore \(b_1\). This gives cost at most \(C_{\rho,M}(h+h^{2/3})N\), proving (Z13). The proof of (44) is a pointwise electrostatic estimate followed by integration and addition of nonnegative kinetic energy, so applies to every spin sector.

For an unbounded set of allowed neutral ball radii, and any \(\xi>0\), we may pack a fraction at least \(1-\xi\) of the target, including a prescribed seed cube if needed, whenever the sizes of target and seed are sufficiently large. This is Step 1 of CMZ's proof of Proposition A.1. In brief, choose \(k\) with \((7/8)^k\le\xi/2\) and \(\eta\le\xi/20\), and use \(k\) allowed radii in decreasing order, each at most \(\eta\) times the previous one, with the largest at most \(\eta\) times the target and seed sizes. The unboundedness allows choosing the list in reverse order. Before inserting a radius \(r\), the \(r\)-boundary loss in the available volume, counting both the outside and expansions of all previous tiles, is at most \(10\eta\) times target volume by scaling volumes by \((1\pm\eta)^3\). A maximal collection covers at least \(1/8\) of what remains after that loss since its doubled balls cover the possible centers. This gives the claimed fraction. We will also use this in two cuboids cut by a coordinate plane at a fixed volume ratio in a cube, with no seed, packing each separately using its own allowed list. The argument is identical by requiring the first radius to be at most \(\eta\) times the shortest half-side of the cuboid. The cuboids are used only for selecting balls in the original target.

## Z5. Limit, continuity and convexity

Fix \(0\le p\le1\), let \(j_N=\lfloor pN\rfloor\), and put
\[
 b_*=\liminf_{N\to\infty}e_{\rm ball}(N,j_N).
\]
It is finite by Z1. For any \(\epsilon>0\), let \(A=b_*+\epsilon\). There is an unbounded set of neutral radii admitting trials of energy at most \(A\) per electron and up fraction within \(\xi\) of \(p\), for any given \(\xi>0\). Use those radii for the balls in (Z13). An optional seed cube at count \(N_w\), energy \(H_w\le M N_w\), must also have up fraction within \(\xi\) of \(p\). Take \(M\) larger than a uniform upper bound of Z1 plus 2, restricting to small \(\epsilon\). For any desired error \(e_0>0\), first take \(h\) small, then \(\xi\) small, and finally the target and possible seed sizes sufficiently large. By (Z13) and (Z2) one obtains
\[
 N e_\Omega(N,j_N)\le A N + H_w-A N_w+ e_0 N ,
 \tag{Z14}
\]
with seed terms omitted if absent. In detail \(m/N\le \xi\), giving the cap and errors at most \(C_\rho h^{-2}\xi+|A|\xi\) per particle besides the last error of (Z13). The up count in the construction differs from \(j_N\) by at most \(2\xi N+1\) with **any** choice of the filler spins. Its correction costs at most \(C_\rho(2\xi+1/N)^{1/27}\) per electron by (Z2) applied to the ground energies. These costs can all be put within \(e_0\).

With no seed this proves convergence for the ball and the upper bound for the cube, by sending \(e_0,\epsilon\) to zero. For a lower bound put a cube of \(N\) particles in a ball of \(64N\) particles at the same density, as in CMZ, Proposition A.1, Step 4. Indeed the radius of the latter exceeds \(\sqrt3\) times the cube half-side. Use the cube at up count \(j_N\) with a near-minimizer of total energy at most \(N(e_{\rm cube}(N,j_N)+\epsilon)\) as the seed in (Z14), with target up count \(j_{64N}\). This gives
\[
 64 e_{\rm ball}(64N,j_{64N})
   \le 63(b_*+\epsilon)+e_{\rm cube}(N,j_N)+\epsilon+64e_0 .
\]
Taking the lower limit and then sending the two tolerances to zero proves the lower bound \(b_*\) in the cube as well.

Define \(e_\rho(p)=b_*\). Taking limits in (Z2) at any two fractions gives the same Hölder estimate for \(e_\rho\). Thus for any sequence \(j/N\to p\), (Z2) comparing with \(j_N\) gives convergence to \(e_\rho(p)\). The maximum in (Z1) converges to zero since otherwise a sequence violating it would have a subsequence with converging fractions. Symmetry follows by exchange of spins.

Finally, for \(p=\lambda p_1+(1-\lambda)p_2\), \(0<\lambda<1\), use the two cuboids of volume fractions \(\lambda,1-\lambda\) in a target cube. In each use the list of balls for its own \(p_i\) and energy cap \(e_\rho(p_i)+\epsilon\). Apply (Z13) on the whole cube and correct the total spins by (Z2). The same estimates as for (Z14) give \(e_\rho(p)\le\lambda e_\rho(p_1)+(1-\lambda)e_\rho(p_2)\) on passing to the limit. This proves convexity and completes (Z1).

**Numerical.** [sector.py](audit/sector.py) tests the warp, inverse separation, conditional displacement costs, smoothed field inequality, spherical averaging and the population and packing estimates in small examples. See its [output](audit/sector.out). The construction and all bounds in this part are written proofs.

