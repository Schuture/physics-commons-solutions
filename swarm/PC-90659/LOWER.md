# Lower estimate by a thermal determinant

**Proved (written proof of the reduction).** The estimates for the resulting pressure are in [THERMAL.md](THERMAL.md), [LOOPS.md](LOOPS.md) and [PRESSURE.md](PRESSURE.md). This file uses the units and constants of the notes. The order of limits is important to this reduction.

## L1. Scales and target pressure

Write \(g=\alpha r_s,\ z=1+|\log g|,\ \rho_*=1/(3\pi^2)\), and again use scaled momenta, with Fermi radius one. Thus the energy per particle in these units is \(g^2 e\). All the auxiliary cutoffs are fixed functions of positive \(g\). Use
\[
 \begin{split}
 L=g^{-100},\quad V=L^3,\quad h=2\pi/L,\quad
 m=g^5,\quad B=g^{-17/25},\quad \lambda=g^{101/100},\\
 \beta=g^{-3/2},\qquad {\cal V}=\beta V,\qquad \mathcal P=g^{-1000}.
 \end{split} \tag{L1}
\]
In the torus of side \(L\) use momenta \(h\mathbb Z^3\), one sum per spin, and normalized sums \(\int_p=V^{-1}\sum_p\) for spatial momentum. The plane waves have absolute value \(V^{-1/2}\). The letter \(n_p={\bf1}_{|p|\le1}\) denotes the spin-independent sea occupation, \(N_0=2\sum n_p,\ \rho_h=N_0/V=\rho_*+O(h)\). For even real multipliers \(w\) let \(W_w\) denote the spin-independent **distinct-particle** interaction with potential \(V^{-1}\sum_q w_q e^{iqx}\), i.e.
\[
 W_w=\frac1{2V}\sum_q w_q(\rho_q^*\rho_q-\mathcal N),
 \qquad
 \rho_q=\sum_{p,\sigma} a^*_{p+q,\sigma}a_{p,\sigma}.
\]
Here \(\mathcal N\) counts all electrons. The definition is by its normal ordered expression when the two summands are separately divergent. When compressing to finite momentum support, compress the distinct-particle operator. Let \(T\) denote the free kinetic energy and \(F\) the filled sea vector.

Define
\[
 \begin{split}
 v_q&={\bf1}_{|q|\ge g}\frac{4\pi g}{|q|^2}
       (e^{-|q|^2/(4B^2)}-e^{-|q|^2/(4m^2)}),\\
 \sigma(p)&=-\int_{|j|\le1}\frac{4\pi g}{|p-j|^2}\,\frac{d^3j}{(2\pi)^3},
 \qquad \mu=\tfrac12(1-\lambda)+\sigma(1),\\
 {\cal H}&=(1-\lambda)T-\mu\mathcal N+W_v ,
 \qquad \mathcal B=\rho_* g^2(e_{\rm ring}+X+\mathcal I_g(P)).
 \end{split} \tag{L2}
\]
The argument \(1\) of the radial function \(\sigma\) means any momentum of length one. The value of \(v\) at zero is zero. Denote the pressure of the compression to \(|p|\le\mathcal P\) by \(p_\beta={\cal V}^{-1}\log\operatorname{Tr}e^{-\beta{\cal H}}\), with both spins and all occupation sectors. We seek
\[
 p_\beta\le -\langle F,{\cal H}F\rangle/V-\mathcal B+O(g^3).
 \tag{L3}
\]
There is no thermodynamic limit on this right side. We prove that (L3) suffices for the desired lower bound on the thermodynamic energy. In particular, a proof of (L3) may use estimates with logarithmic dependence on the dimension of a polynomial-size one-body matrix.

## L2. A short-range estimate

**Proved.** On the full torus use
\[
 u_q=4\pi g(1-e^{-|q|^2/(4B^2)})/|q|^2,\qquad u_0=\pi g/B^2.
\]
This is the periodization of \(g\,{\rm erfc}(B|x|)/|x|\), denoted \(u(x)\) in position variables. We prove, with \(K=T-\langle T\rangle_F-(\mathcal N-N_0)/2\),
\[
 W_u-\langle W_u\rangle_F
 \ \ge\ u_0\rho_h(\mathcal N-N_0)-\lambda K-C V g^3 .
 \tag{L4}
\]
Here and below a form estimate for each normalized vector implies the indicated operator inequality. For (L4) we can work on finite-momentum vectors, with constants independent of their momentum support. The sharp cutoff \(B\) in (L1) refers to the Gaussian scale, not a sharp projection. The treatment of excitation fields follows [Lauritsen, Lemmas 5.3, 5.4 and (6.3)](https://hexagonmath.org/pdf/2612.03995v1), with a refinement for the incoming particles below that scale. Details follow since a coarser bound for the shifts need not suffice here.

Use excitation operators \(b_p=a_p\) for particles outside the ball and \(c_i=a_i^*\) for holes inside, carrying along the spin. Write \(n\) for the expectation of their total number, \(k=\langle K\rangle+Vg^8\). The excitation energy of a label is its distance \(||p|^2-1|/2\) in energy from the surface. Counting modes of energy \(\le d\) by surrounding each lattice point with its cube gives \(C V d\) for \(g^4\le d\le2\). Consequently
\[
 n\lesssim \sqrt{Vk}+k .
 \tag{L5}
\]
Indeed use \(d=\sqrt{k/V}\) up to unit size and \(n\lesssim V+k\) above this range. Replacing energies smaller than \(g^4\) by \(g^4\) increases the expected kinetic cost by at most \(CV g^8\).

Put \(A_q=\sum_{p-i=q,\sigma} c_{i,\sigma} b_{p,\sigma}\), where the summands have the specified hole and particle labels. Then
\(\rho_q=N_0{\bf1}_{q=0}+A_q^*+A_{-q}+M_q\), where \(M_q\) is the sum of particle shifts \(b_{p+q}^* b_p\) minus the hole shifts \(c_i^* c_{i+q}\), in each case with both endpoints admissible and spin summed. At zero \(A_0=0,\ M_0=\mathcal N-N_0\). The CAR give
\[
 \begin{split}
 W_u-\langle W_u\rangle_F-u_0\rho_h M_0
  ={}&\sum_{p,\sigma}(-s_p)\!\left(\int_i n_i u_{p-i}\right) n^{\rm exc}_{p,\sigma}\\
 &+\frac1V\sum_q u_q(A_q^* A_q+A_q^* M_{-q}+M_{-q}^* A_q)\\
 &+\frac1{2V}\sum_q u_q(A_q^*A_{-q}^*+A_{-q} A_q+{:}M_q^* M_q{:}),
 \end{split} \tag{L6}
\]
where \(s_p=+1\) outside the ball and \(-1\) inside, and colons indicate normal ordering in the excitations. Here the scalar spin sum in the Fock term is only over the external label. To check the identity, use \([A_q,A_q^*]=\sum_{p-i=q,\sigma}(1-n^{\rm exc}_{p,\sigma}-n^{\rm exc}_{i,\sigma})\) and \([M_{-q},A_q^*]=0\), since a contraction in the latter would create a particle and a hole of the same label. The mixed products in \(\rho_{-q}\rho_q\) include \(M_{-q} A_q^*\) and \(A_{-q}^* M_q\). Commute the former and reverse \(q\) in the latter, giving two copies of \(A_q^*M_{-q}\) in the sum. Normal ordering \(M_q^*M_q\) adds the number of occupied excitation labels able to make the shift. Combining these terms with \(-\mathcal N\) gives the first line, the zero-mode sea cross term and the sea scalar. This verification works with any finite symmetric transfer cutoff, then by matrix elements. The absolute value of the first line in expectation is at most \(C g n/B^2\).

For position fields use \(b(x)=V^{-1/2}\sum e^{ipx}b_p\), \(c(x)=V^{-1/2}\sum e^{-i i\cdot x}c_i\), where the first \(i\) in the hole exponent is the imaginary unit. A spin index on each field is implicit. Products of two fields are summed in squared norm over spins. For a normalized vector \(\psi\),
\[
 \sup_y\int dx\,\|c(x)b(x+y)\psi\|^2 \lesssim z k,\qquad
 \int_q\|A_q\psi\|^2\lesssim z k .
 \tag{L7}
\]
For the first bound split depths into dyadic bands \(d\) from \(g^4\) to constant order, including the smallest layer. A field in the band has operator norm \(\le C\sqrt d\) by CAR, and its integrated squared norm on \(\psi\) is at most \(C k_d/d\), with \(\sum k_d\lesssim k\) by the floor bound. Anticommute the narrower field to the left. In \(L^2(dx)\) a pair of bands costs \(C\sqrt{\min(d,e)/\max(d,e)}\sqrt{k_{\max(d,e)}}\). Sum this geometric progression for the lower index, then use Cauchy–Schwarz over \(O(z)\) possible upper indices. For particle energy above a fixed constant use the unrestricted hole field norm \(O(1)\). Fourier Parseval at \(y=0\) gives the second estimate. Moreover for \(r\ge 4\)
\[
 \int_{r\le|q|<2r}\|A_q\psi\|^2\lesssim k/r^2 ,
 \tag{L8}
\]
by using the particle projection \(|p|\ge r-1\) and again the unrestricted hole field norm. This argument applies to both spin sums by the inequality for a sum of two squares.

Write
\[
 P_+=\tfrac12\sum_{a=b,c}\int dx\,dy\,u(x-y)\|a(x)a(y)\psi\|^2\ge0.
\]
The expectation of the last normal ordered \(M\) term in (L6) is \(P_+-\int u(x-y)\|b(x)c(y)\psi\|^2 dx\,dy\), hence is at least \(P_+-C g z k/B^2\). This uses pointwise positivity and the mass \(u_0\). The \(A_q^* A_q\) term is nonnegative.

Use one low band \(|q|<8\) with \(r=1\) and dyadic bands \(r\le|q|<2r\) for \(r=8,16,\dots\). Denote the square integral in a band by \(\int_{[r]}\). In this notation
\[
 \begin{split}
 \int_{[r]}\|M_q\psi\|^2
 &\lesssim r^3 n+B^3 k/r^2+B^2 P_+/g\qquad(r\le B),\\
 \int_{[r]}\|M_q\psi\|^2
 &\lesssim r^3 n+r^2 P_+/g\qquad(r>B).
 \end{split} \tag{L9}
\]
To prove these bounds, for particles in any projection onto a set of momenta let \(D_q\) shift particles with both endpoints in the projection. Normal ordering with a positive Fourier Gaussian weight \(\exp(-|q|^2/(8H^2))\) gives
\[
 \int_q e^{-|q|^2/(8H^2)}\|D_q\psi\|^2\lesssim
 H^3 n_{\rm proj}
 +\frac{H^2}g\int u(x-y)
        \|b_{\rm proj}(x)b_{\rm proj}(y)\psi\|^2 dx\,dy,\qquad H\ge B.
\]
The first term counts the possible shifted labels for each occupied input. For the second the periodized Gaussian kernel in space is at most \(C H^2 u/g\) pointwise. Indeed \(u_q/g=4\pi\int_0^{1/(4B^2)}e^{-s|q|^2}\,ds\), so use the Gaussian weight \(e^{-|q|^2/(8H^2)}\) and the interval \([1/(8H^2),1/(4H^2)]\). This weight dominates the desired band up to a fixed factor. The same normal ordering applies to holes, with opposite shifts. This proves the second bound using \(H=r\) and unrestricted fields. 

For the first bound take \(H=B\) and retain only shifts between particles of momenta \(\ge16r\) in modulus. Their input number is at most \(C k/r^2\). The weighted pair integral of the projected fields is at most \(C(P_++u_0 r^3 n)\). To see this, subtract the omitted low field from each field in the product. In every term with a low field anticommute that one to the left, use its squared operator norm \(O(r^3)\), and integrate the other field against the mass \(u_0\). For all remaining shifts in \([r]\) both endpoints are \(\le24r\), including the hole shifts. They can be written on this band as the difference of complete shifts within the ball of radius \(24r\) and within the annulus from \(16r\) to \(24r\), plus the hole part. Their square integrals over all transfers cost \(C r^3 n\) by Parseval on \(a^*(x)a(x)\) and the norm of the restricted creation field. This proves (L9).

For the two-creation terms in pair variables use \(\int_{[r]}\|A_{-q}^*\psi\|^2\lesssim \int_{[r]}\|A_{q}\psi\|^2+V r^3\). Thus by Cauchy–Schwarz and \(u_q\lesssim g/\max(r,B)^2\), (L7)–(L8) bound their total absolute expectation, with the conjugates, by
\[
 C g z k/B^2 + Cg \sqrt{V k}\,(\sqrt z/B^2+B^{-3/2}).
\]
For the terms \(A_q^*M_{-q}\) and adjoints combine (L7)–(L9) in the same way, since the bands are symmetric under \(q\mapsto -q\). Explicitly for \(r\le B\) the resulting sum is bounded by
\[
 C\frac{g}{B^2}\sum_{r\le B}
     \frac{\sqrt{zk}}r\left(r^{3/2}\sqrt n+B^{3/2}\sqrt k/r+B\sqrt{P_+/g}\right)
 \lesssim g\sqrt{zkn}/B^{3/2}+g\sqrt z\, k/\sqrt B+\sqrt{gz k P_+}/B .
\]
For \(r>B\) the sum costs \(C g\sqrt{kn}/B^{3/2}+C\sqrt{g k P_+}/B\). Use \(n\lesssim V+k\) in the cubic terms and absorb the \(P_+\) products into \(P_+/2+C g z k/B^2\). All pure \(k\) coefficients are \(o(\lambda)\). For the Fock term use (L5). The terms containing \(\sqrt{Vk}\) cost at most \(\lambda k/2+C V g^2 z/(\lambda B^3)\) by the scalar square inequality. The last power is \(g^{3.03}z\). This proves (L4), including the cost of the artificial floor in the estimates.


## L3. From the pressure estimate to the physical gas

**Proved (implication).** First, (L3) gives
\[
 {\cal H}-\langle{\cal H}\rangle_F\ \ge\ V\mathcal B-O(Vg^3)
 \tag{L10}
\]
on the full torus. Indeed a finite Hamiltonian has minimum eigenvalue at least minus its log partition function divided by \(\beta\). To remove the momentum compression, \(W_v\ge-CgB\mathcal N\) by its density squares and \(\int_q v_q\lesssim gB\). The kinetic energy in a sector of \(j\) electrons is at least \(c V^{-2/3}j^{5/3}-Cj\) by counting plane waves up to a constant times \((j/V)^{1/3}\). Thus \(j>C_0 V\) with \(C_0\) large is immaterial. For \(j\le C_0 V\), \(\|W_v\|\le C V^2 gB\) by boundedness of its position multiplier. The kinetic energy on the complement of the all-low projection is at least \(\mathcal P^2/2\). Complete the square in the off-diagonal block using \(2ab\le t a^2+b^2/t\), with a cost at most \(C V^4(gB)^2/\mathcal P^2=o(Vg^3)\) on the projected space and at most \(\mathcal P^2/8\) on the complement. The projections commute with the kinetic and number operators, proving (L10).

Let \(j_m(x)=g\,{\rm erfc}(m|x|)/|x|\) and use its periodization on the torus. It is nonnegative and has mass \(J_0=\pi g/m^2\). Its Fourier coefficients in the above convention are \(j_q=u_q+v_q+l_q\), including a separate zero coefficient \(l_0=J_0-u_0\). For \(0<|q|<g\) the \(l_q\) equal the expression for \(v_q\) without the indicator and otherwise vanish. This follows from the heat integral in L2. For the nonzero \(l\)-modes drop their positive density squares. Relative to their sea expectation, the loss is bounded by \(C V g^3\) plus a linear term \(-\tfrac12\int_{q\ne0} l_q(\mathcal N-N_0)\) in the lower estimate. Indeed \(\|\rho_q F\|^2\lesssim V |q|\) for \(q\ne0\) small, by the shell count and \(h\le|q|\), and \(\int_{0<|q|< g} l_q |q|\lesssim g^3\). The zero mode gives the tangent of \(l_0(\mathcal N^2-\mathcal N)/(2V)\) at \(N_0\). Thus (L4) and (L10), using the exact definition of \(K\), yield
\[
 T+W_j\ \ge\
 \langle T+W_j\rangle_F+\mu_*(\mathcal N-N_0)+V\mathcal B-O(Vg^3),
 \quad
 \mu_*=\mu+\lambda/2+J_0\rho_h-l_0/(2V)-\tfrac12\int_{q\ne0}l_q .
 \tag{L11}
\]
In particular \(|\mu_*|\lesssim g^{-9}\). The calculation has been on finite plane-wave vectors. For a fixed sector and fixed cell the periodic Coulomb singularity is locally the ordinary Coulomb singularity plus a bounded potential. Approximation by Fourier polynomials in the kinetic form domain is valid by local Hardy, or by using a smooth partition of unity around the singularity and the same full-space bound used in Section 1. This extends (L11) to those sectors.

The sea value per volume is
\[
 \frac{\langle T+W_j\rangle_F}{V}
 =\rho_*\left(\frac3{10}-\frac{3g}{4\pi}\right)
    +\frac12 J_0\rho_*^2+O(g^4).
 \tag{L12}
\]
Indeed its potential part is \(J_0\rho_h^2/2-\int_p\int_{p'} n_p n_{p'} j_{p-p'}\), with \(j_0=J_0\). The difference between the exchange integral and the full Coulomb integral is \(O(gm)\), by the Gaussian tail in the removed multiplier. Cubical errors are \(O(h g^{-20})\) since \(|j|\lesssim g/m^2\), its Lipschitz bound is \(O(g/m^3)\), and the balls have boundary strips of volume \(O(h)\). The two continuum sea integrals were computed in U10.4.

Consider a neutral physical Dirichlet cube after scaling, of volume \(N/\rho_*\), for the moment at fixed \(g\). The complementary potential \(g\,{\rm erf}(m |x|)/|x|\) has nonnegative Fourier transform. With the background its energy is bounded below by the negative of the point diagonals, \(-N g m/\sqrt\pi\). For \(j_m\) the electron-background attraction is bounded below by \(-J_0\rho_* N\). Its background self-energy divided by \(N\) tends to \(J_0\rho_*/2\) as \(N\to\infty\) by integrability of \(j_m\) and convergence of the normalized intersection volume for every fixed shift.

Use a partition of unity in squares with spacing \(D=L-6w,\ w=g^{-20}\). In one dimension take translates of a profile equal to one on the central interval of length \(D-w\), with sine and cosine transitions of length \(w\) at its two ends and zero outside the length \(D+w\). Adjacent squares add to one. Tensor the construction and denote the resulting functions by \(\chi_j\). Then \(\sum_j|\nabla\chi_j|^2\le C/w^2\). The one-body map \(f\mapsto\bigoplus_j\chi_j f\) to a direct sum of tori of side \(L\) is isometric, after extension by zero. Its exterior powers preserve the two spin sectors. The sum of the new kinetic energies exceeds the original by at most \(C N/w^2\), by the product rule and \(\sum_j\chi_j\nabla\chi_j=0\). Keeping only interactions within each summand decreases the \(j_m\) energy before periodization, since \(\sum_j\chi_j(x)^2\chi_j(y)^2\le1\). The images in each such summand are at distance at least \(5w\) with Gaussian decay, so that the increase is bounded by \(O(g^M)\) for **every** fixed \(M\) per retained pair. A bound per electron requires controlling the sum over pairs. Here is a justification that does not require a bound on the local particle numbers. For two points in a common support their original distance can be large and a padded image can be shorter. Put \(\epsilon=g^{50}\). The additional cost is at most \(C_M g^M\sum_j \langle \mathcal N_j^2\rangle\). To control this square by the short-range interaction, divide each summand into subcubes of side at most one and at least \(1/2\). For particles in a common subcube \(j_m\ge c g\). The *unperiodized* retained interaction in the summands is thus at least
\[
 c' g V^{-1}\sum_j\langle\mathcal N_j^2\rangle-C g N
\]
by Cauchy–Schwarz on the subcube counts, a pointwise estimate in the direct sum. Therefore the image error is bounded by \(\epsilon\) times that retained interaction plus \(O(g^{40})N\), using the Gaussian decay to take \(M\) arbitrarily large. It follows, using nonnegativity of the kinetic energy, that the original kinetic plus pair energy is at least \(1/(1+\epsilon)\) times the sum of the periodic kinetic and pair energies less \(C N(w^{-2}+g^{40})\). No large-occupation truncation has been made here.

Apply (L11) in every summand meeting the Dirichlet cube, including in the vacuum sector. The number of these divided by the physical scaled volume tends to \(D^{-3}\) at fixed \(g\), and the sum of the expected particle numbers is \(N\). Since \(V/D^3=1+O(w/L)\), the error per electron made in replacing this ratio by one and \(\rho_h\) by \(\rho_*\) in the linear terms and sea polynomial is at most \(C g^{-9}(w/L+h+\epsilon)=O(g^4)\). Thus (L12) cancels the net short-range background energy. Taking the box limit and dividing by \(g^2\) proves from (L3)
\[
 e_c\ge e_{\rm ring}+X+\mathcal I_g(P)-O(g).
 \tag{L13}
\]

## L4. Finite time, removal of the phase and a subgaussian estimate

**Proved.** In the remainder of the reduction use the finite momentum set of (L3). Write
\[
 E(p)=(1-\lambda)(|p|^2-1)/2+\sigma(p)-\sigma(1),\qquad c(p)=-\sigma(p).
\]
Thus the one-body Hamiltonian of \({\cal H}\) is \(E+c\). Use a time step \(\Delta=\beta/n_t\) with \(n_t\) even and polynomially large in \(1/g\). Its exponent can be fixed sufficiently large throughout. In particular all errors below called time-mesh errors will be \(O(g^{10})\) in pressure. The estimates on normalized matrices will depend at most logarithmically on \(n_t\), except when exponentially or arbitrarily power-small events are discarded.

At each step \(j\) take independent copies of a real centered Gaussian trigonometric polynomial \(\phi_j\), with covariance kernel
\(\Delta^{-1}\int_q v_q e^{iq(x-y)}\), restricting the sum to differences of retained momenta. Write \(M(\phi)\) for multiplication followed by compression, and \(\Gamma(A)=\bigoplus_r\wedge^r A\) for the full exterior functor. With tensor factors for the two spins define
\[
 B_{\pm}(f)=\mathbb E_\phi\big[
 \Gamma(I-\Delta(E+c)+i\Delta M(\phi+f))
 \ \otimes\
 \Gamma(I-\Delta(E+c)\ \pm i\Delta M(\phi+f))\big].
\]
Only \(B_+(0)\) is used for the original Hamiltonian. The following norm expansion is uniform in the finite Fock space,
\[
 B_+(0)=I-\Delta{\cal H}+O(\Delta^2\,{\rm poly}(g^{-1})),\qquad
 B_-(0)=I+O(\Delta\,{\rm poly}(g^{-1})).
 \tag{L14}
\]
Here and below a polynomial in this step may depend on \(L,\mathcal P\) through their fixed powers in (L1). Indeed in each tensor power expand the factors before antisymmetrizing. A single deterministic insertion gives the free term. Two Gaussian insertions on distinct particles give the compressed interaction with its minus sign and the correct power \(\Delta\). There is no self term. More generally the norm of the terms with \(r\) deterministic and \(2s\) random insertions is bounded by \((C_g\Delta)^{r+s}\) with \(C_g\) polynomial. This follows by counting at most the one-body dimension to the power \(r+2s\) times fixed spin factors, bounding each Gaussian moment by its pairings, at most \((2s)^s\), and using the same dimension as a bound on \(2s\) up to a factor two. Each contracted Fourier sum has norm at most \(\int v_q\). The series of these bounds is geometric for sufficiently small \(\Delta\). Both expected operators are self-adjoint by sign symmetry, hence positive definite for the choices here. It follows by diagonalization and the operator logarithm series that the log traces of \(B_+(0)^{n_t}\) and \(e^{-\beta{\cal H}}\) differ by at most \(\beta\Delta\,{\rm poly}(g^{-1})\), since ordered eigenvalues of two Hermitian matrices differ by at most the norm of the difference.

In real one-body bases, \(B_-(0)^{n_t}\) has trace equal to the Gaussian average of the absolute square of a determinant. For the plus sign the trace is the average of the square itself. This follows by independence, multiplicativity of \(\Gamma\) and \({\rm Tr}\,\Gamma(A)=\det(I+A)\) from the principal minors. Hence
\[
 p_\beta\le {\cal V}^{-1}\log {\rm Tr}\,B_-(0)^{n_t}+O(g^{10}).
\]
For a space-time matrix use the measure \(dx\,\Delta\) on each time slice and the usual normalized Fourier bases, with antiperiodic time boundary for fermion labels and periodic for field labels. With \(\omega=(2k+1)\pi/\beta\) represented modulo \(2\pi/\Delta\), put
\[
 D(p,\omega)=(e^{i\omega\Delta}-1)/\Delta+E(p),\qquad G=D^{-1}.
\]
The determinant relative to the free one is \(\det(I+G(c+iM(\phi)))\). In fact the space-time operator before division by the free determinant is the difference of the forward shift and the block diagonal list of one-step matrices, divided by \(\Delta\), with antiperiodic wrap. Elimination of successive variables gives the determinant of identity plus the ordered product, up to the same constant in numerator and denominator. The sign of the imaginary term may be reversed by conjugation. Thus
\[
 p_\beta\le p_0+{\cal V}^{-1}\log\mathbb E_{\gamma_v}
       \exp{\cal L}(\phi)+O(g^{10}),\quad
 {\cal L}(\phi)=2\log|\det(I+G(c+iM(\phi)))| ,
 \tag{L15}
\]
where \(p_0=(2/{\cal V})\sum_p\log(1+(1-\Delta E(p))^{n_t})\). The space-time Gaussian \(\gamma_v\) has covariance multiplier \(v_q\) on all periodic frequency labels. Restrict to its range.

Let \(\nu\) denote the probability law with density proportional to \(\exp{\cal L}\) relative to \(\gamma_v\). Its crucial property is
\[
 \mathbb E_\nu\exp\langle l,\phi\rangle
       \le\exp\langle l,v l\rangle .
 \tag{L16}
\]
Here the real inner product is for the space-time measure. For a real shift \(f\) of one time slice, let \(C(f)=B_-(0)^{-1/2} B_-(f) B_-(0)^{-1/2}\). We claim
\(\|C(f)\|\le\exp(C_g\Delta^2\|f\|_{L^2(dx)}^2)\)
for polynomial \(C_g\). Indeed \(B_-(f)^*=B_-(-f)\). The coefficients in \(C(f)\) of homogeneous degrees \(k\ge1\) have norms at most \(2(A_g\Delta\|f\|_2)^k\), by the counting in (L14), increasing \(A_g\) for the dimension and the Fourier bound on \(\|M(f)\|\). The skew-adjoint linear coefficient and the higher-order bounds imply the asserted estimate for all \(f\) by the scalar recurrence proved in L4.2 below. The same subsection proves the trace bound
\[
 \big|{\rm Tr}\prod_j B_-(f_j)\big|
 \le {\rm Tr} B_-(0)^{n_t}\prod_j\|C(f_j)\|
\]
by Cauchy–Schwarz. Shifting the original Gaussian by \(f=v l\) in the moment generating function now costs at most \(\exp(C_g\Delta\|v l\|_2^2)\) in addition to \(\exp(\langle l,v l\rangle/2)\), with the joint space-time norm. Since \(\sup v_q=O(g^{-1})\), (L16) follows. This proof does not assert pointwise log concavity of the determinant law.



### L4.1 One explicit time mesh and the order of the choices

**Proved.** Here are power allowances for the time step, to make clear which approximations depend on the number of frequencies. For example, one can take
\[
 \mathfrak d=g^{-5000},\qquad
 n_t=2\lceil\beta\mathfrak d^{200}\rceil,\qquad
 \Delta=\beta/n_t\asymp\mathfrak d^{-200}.
\]
This is a theoretical choice. The following bookkeeping verifies that it suffices. It is separate from the errors of order \(\beta^{-2}\) due to the actual nonzero temperature.

1. The dimension of a one-time spin orbital space, the number of spatial transfers, all spatial sums of 1 on the cutoffs, \(V,\beta,\sup|E|,\sup|c|,\sup v,\int_q v_q\) and \(\|M(f)\|/\|f\|_{L^2(dx)}\) for a nonzero spatial field are each at most \(\mathfrak d\) for small \(g\). For the count use \(C V\mathcal P^3=O(g^{-3300})\). For the multiplication bound sum absolute normalized Fourier coefficients and apply Cauchy–Schwarz. In (L14), the choices of \(r\) deterministic insertions, \(2s\) Gaussian insertions and \(k\) insertions of \(f\) cost at most \((2\mathfrak d)^{r+2s+k}\). The pairings cost at most \((2\mathfrak d)^s\) and the operator factors at most \(\mathfrak d^{r+s+k}\|f\|_2^k\) besides \(\Delta^{r+s+k}\). Thus \(\mathfrak d^6\) suffices in the geometric series for each order \(r+s+k\). In particular the transfer logarithm divided by \(\Delta\) has error \(O(\Delta\mathfrak d^{12})\). For \(C(f)\) one can take \(A_g=\mathfrak d^7\) after summation in \(r,s\). The degree is at most \(2\lfloor\mathfrak d\rfloor\), so the cost \(2\cdot2\lfloor\mathfrak d\rfloor(A_g\Delta\|f\|_2)^2\) in L4.2 allows \(C_g=\mathfrak d^{17}\) in the exponential of (L16)'s proof.
2. In T1 take \(|x|\le\mathfrak d\). The function \(-\Delta^{-1}\log(1-\Delta x)\) differs from \(x\) by \(O(\Delta\mathfrak d^2)\), and its derivative from one by \(O(\Delta\mathfrak d)\). Since the first two derivatives of the thermal occupation are bounded by \(C\beta,C\beta^2\), the errors for \(m(1-\Delta x)\) and its derivative in \(x\) are \(O(\Delta\mathfrak d^3),O(\Delta\mathfrak d^4)\). In (T3), \(R_0=(la-a')/\Delta\) satisfies \(|R_0|\gtrsim |D|+|s|\) on the cyclic range, and
\[
 |a R_0-(D+is)|\lesssim\Delta(\mathfrak d+|s|)(|D|+|s|).
\]
The occupation difference is bounded by \(\min(1,\beta|D|)\) and its replacement error by \(C\Delta\mathfrak d^4|D|\). Dividing gives the uniform allowance \(C\Delta\mathfrak d^6\) in the two-line sum, including the coincidence by continuity. The error for \(\chi\) is at most \(C\Delta\mathfrak d^7\), and for \(w,W\) at most \(C\Delta\mathfrak d^{10}\) by the denominator bound. The free logarithm divided by \(\beta\) has error \(O(\Delta\mathfrak d^2)\) per momentum by the same log expansion.
3. The contact and the linear terms always use the exact sums. For (T17),(T19) a product of one time error with another costs at most \(C\Delta\mathfrak d^{20}\) after summing in that frequency, since \(\int_s 1=1/\Delta\). A comparison factor \(B_p\) or \(\chi_c\) there costs at most \(C\mathfrak d^3/(1+|s|)\), with normalized time sum at most \(C\mathfrak d^4\) and integrated squared tail past the cutoff at most \(C\Delta\mathfrak d^6\). For the log use its derivative after linear subtraction, bounded by \(2|v\chi|\) as a derivative in \(v\chi\). These bounds leave \(C\Delta\mathfrak d^{40}\) for all those replacements, allowing the three momentum sums and the two external potential factors. In (T11)–(T15), (T21), T5.1 and the four-line estimate in D5, an error in an interaction multiplier can be bounded by its supremum. Each of at most three independent time sums paired with a propagator costs \(O(1+|\log\Delta|+|\log g|)\le C\mathfrak d\) by (T6), and one remaining propagator costs \(C\mathfrak d\). For the restricted central-frequency replacement in (T15) the error \(C\Delta\) multiplies a summable frequency majorant in (T13). Thus \(C\Delta\mathfrak d^{60}\) more than covers these errors, including spatial sums. In particular this allowance is \(o(g^{10})\).
4. The general degree estimates in D1–D6 use **exact** finite frequency sums with (T6),(T12), the exact \(w_h\) and the upper bound \(2v\). They do not expand the time error into a separate term for every long word. The same holds for the matrix estimates of P2–P7.1. Spatially high closed loops are smaller than any fixed power by T5.1 even after polynomial costs at the fixed mesh exponent. Only after fixing that exponent are the finite high-block truncation lengths and the Cauchy order of P7.2 chosen. Constants for the estimates at those orders need not be uniform in the orders.

The allowances here work also with the bounded changes of units in S4.1. [mesh.py](audit/mesh.py) gives numerical tests at much coarser steps.


### L4.2 Independent checks of the subgaussian bound

**Proved.** Here is the trace inequality used above. For a fixed Hermitian matrix \(B\), arbitrary contractions \(C_j\) in operator norm, and an even length \(2m\),
\[
 |\operatorname{Tr} B C_1 B C_2\cdots B C_{2m}|
       \le \operatorname{Tr} B^{2m}. \tag{L17}
\]
Include identity and the adjoints of the \(C_j\) in a finite alphabet along with the original matrices. Maximize the absolute trace over all words of this length in the alphabet, choosing among maximizers one with the fewest nonidentity letters. If a nonidentity occurs, rotate the word to put one last. Split the product as \(X C Y D\) with \(X,Y\) each containing \(m\) copies of \(B\) and \(m-1\) letters and \(D\ne I\). By Hilbert–Schmidt Cauchy–Schwarz,
\[
 |\operatorname{Tr} X C Y D|^2
 \le \|XC\|_2^2\|YD\|_2^2
 \le \operatorname{Tr}(XX^*)\operatorname{Tr}(YY^*) .
\]
Both traces on the right come from allowed words, by inserting identity at the two joins. Both must therefore maximize. Together their number of nonidentity letters is strictly less than twice the original, a contradiction. This proves (L17), which applies by cyclicity to the products of \(B^{1/2} C_j B^{1/2}\) when \(B\ge0\). For non-contractions first normalize each letter by its norm, with zero letters immediate.

For the norm of a shifted letter, write \(C=I+K+\sum_{j=0}^{D_0-1}P_j\) with \(K^*=-K,\ \|K\|\le2x,\ \|P_j\|\le2x^{j+2}\). Take \(x=A_g\Delta\|f\|_2\) as in L4.1. Then \(\|I+K\|\le\sqrt{1+4x^2}\le\exp(2x^2)\). The same follows on multiplying the letter on the left by an arbitrary matrix in the Hilbert–Schmidt norm, since the cross term has zero real trace. For \(x\ge0\) we have \(x\le1+2x^2\le e^{2x^2}\), whence
\[
 e^{2(j+1)x^2}+2x^{j+2}\le
 e^{2(j+1)x^2}(1+2x^2)\le e^{2(j+2)x^2}.
\]
Adding one coefficient at a time gives \(\|C\|\le e^{2(D_0+1)x^2}\). This proof is independent of the size of the Fock space once the coefficient bounds have been obtained.

**Computer-assisted (certified), with single-step hypotheses.** Run `bash submission/lean/shift.sh` after `matrix.sh`. The [reflection](lean/ReflectTrace.lean), [shifted trace](lean/ShiftedTrace.lean), [independent integrals](lean/IndependentTrace.lean), [Gaussian translation](lean/GaussianTransfer.lean) and [polynomial estimate](lean/PolynomialShift.lean) check the implication from the shifted one-step bounds to (L16). Specifically `Pressure.subgaussian_of_polynomial` treats a real inner product space for one time slice with translation invariant measure, e.g. Lebesgue measure times the standard normal normalization. It multiplies the Gaussian weight \(e^{-\|x\|^2/2}\) explicitly. It takes an integrable weighted matrix \(T(x)\) per slice and a test vector \(l_j\) for each slice. With \(B=D^2,\ D^*=D\) it assumes means \(B\) for \(T(x)\), \(D C_j D\) for \(T(x+l_j)\), and the polynomial bounds just proved with \(2(D_0+1)x_j^2\le\|l_j\|^2/2\). The output is a bound for the absolute value of the trace integral with factor \(e^{\sum_j\langle x_j,l_j\rangle}\) by \(e^{\sum_j\|l_j\|^2}\) times the unshifted absolute integral value. The normalization and trace are inside the integral before taking the absolute value.

To apply it take whitened variables, so \(\phi_j=\Delta^{-1/2}v^{1/2}x_j\) on the spatial field range. Here \(x_j\) now denotes a Gaussian vector, distinct from the scalar coefficient size in the recurrence. For a space-time test \(l\) use \(l_j=\Delta^{1/2}v^{1/2}l(\cdot,j)\). Then the shift of \(\phi_j\) is \(f_j=v l(\cdot,j)\) and \(\Delta\|f_j\|_2^2\le\|v\|\|l_j\|_2^2\). Thus the cost condition follows by L4.1. Take \(T\) to be the tensor of exterior powers in \(B_-\) before averaging. Integrability of all weighted entries follows from polynomial growth. The product trace is nonnegative by the modulus square identity, so division by the positive normalization gives (L16). These last application details, including the single-slice coefficient count, are written arguments. [trace.py](audit/trace.py) tests the inequalities numerically.

