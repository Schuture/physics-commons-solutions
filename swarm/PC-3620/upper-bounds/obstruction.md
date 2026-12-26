# An obstruction to strengthening the weighted singular count

**Refuted.** The following possible strengthening of the three-dimensional proof fails even in the scalar case. In two opposite physical sectors, one cannot always make the integrated count of singular values above 2 in the weighted cross interaction as small as \(O(\delta^q)\) at weight scale \(t=\delta^q\), for any fixed \(5/3<q\le2\). The construction below gives a certificate by approximate eigenvectors. It uses many shallow transverse wells aimed in different directions and one high-frequency grating per pair of wells. The obstruction concerns **a method**. Whether the full medium has a spectral gap at the test energy is left open.

All statements in §§1–6 are **proved**, including the refutation just stated. Constants in this auxiliary result may depend on the fixed exponent, and assertions in \(N\) are for all sufficiently large integers \(N\).

## 1. Precise statement

Use momentum \(\xi=(p,z)\in\mathbb R^2\times\mathbb R\), unit vector \({\bf z}=(0,0,1)\), energy \(|\xi|^2-1\) and two caps of the annulus
\[
   \mathcal A_\pm=\{\xi:\ ||\xi|^2-1|<2^{-8},\
            |\xi/|\xi|\mp{\bf z}|<1/1024\}.
\]
The same argument works with larger angular sectors inside angular distance \(1/10\) of the respective poles. Use \(P_\pm\) for the corresponding projections. For \(H=-\Delta-1-eV\) with \(e=\delta\), define the compressions and weights on their ranges by
\[
 C_\pm=P_\pm H P_\pm,\quad D_\pm=|C_\pm|+t,\quad
 K=eD_+^{-1/2}P_+ V P_-D_-^{-1/2}.
\]
Use the fibre trace \(\mathcal T\) of Part I, with no division by the reciprocal cell volume. We show that for \(5/3<q\le2\) there is a sequence of \(e\to0\) and admissible real periodic \(V\) such that, with \(t=e^q\),
\[
       e^{-q}\mathcal T\big({\bf1}_{(2,\infty)}(|K|)\big)
                        \longrightarrow\infty .                 \tag{O1}
\]
The unscaled count can in fact be forced to exceed \(e^{5/3+\eta}\) for any prescribed \(\eta>0\). This also rules out a bound of order \(e^q\) on the sum of squared and first norm costs in a splitting \(K=K_\infty+K_2+K_1\) with \(\|K_\infty\|\le1\), by the singular truncation argument of (P16). Multiplying \(t\) by a fixed positive constant has no effect on the proof.

## 2. Parameters and lattice

Fix \(q,\eta\) and choose \(0<\mu\le 1/1000\) so small that
\[
 \frac{5/2+76\mu}{3/2+36\mu}<\min(q,5/3+\eta).
\]
For integer \(N\) tending to infinity set
\[
 b=N^{-\mu},\quad c=1/8192,\quad \gamma=c/N,\quad
 \kappa=N^{-1} b^{20},\quad \Omega=\kappa\gamma,\quad
 w=\kappa^2 b^{-4}.
\]
Use
\[
                e=10^4 w\sqrt{N\log N},
   \qquad a_f=\frac1{10^4 N\sqrt{\log N}} .
\]
The logarithms here are natural. Thus \(e=10^4 N^{-3/2-36\mu}\sqrt{\log N}\). Take the rectangular reciprocal lattice with spacings
\[
      (\kappa N^{-20},\ \kappa N^{-20},\ \Omega N^{-20}).
\]
At the test energy 1 the three direct period lengths in wavelengths are \(N^{20}/\kappa,N^{20}/\kappa,N^{20}/\Omega\).

Let \({\bf e}_1,{\bf e}_2\) be the transverse coordinate vectors. Take the slow part of the potential to have coefficients \(s_{di}w/e\) at both signs of
\[
         (\kappa {\bf e}_d,\Omega i),\qquad
         d=1,2,\quad i=0,\ldots,N-1,\qquad s_{di}\in\{-1,1\}.    \tag{O2}
\]
The fast part will have coefficients \(\pm a_f\), equal at opposite frequencies, on \(N^2\) pairs near \(\pm2{\bf z}\), specified after solving the slow problem. The slow and fast sup norms can each be made at most \(1/2\). Here is the sign choice argument, also allowing the fast frequencies to depend on the chosen slow signs.

In \(2\pi\)-periodic cell coordinates all frequencies have integer coordinates of magnitude at most \(N^{24}\) for sufficiently large \(N\). For \(m=2N\) or \(N^2\) cosine terms \(2s_i\cos(q_i\cdot x)\), a sum \(S\) with independent fair signs satisfies
\(\mathbb E\exp(h S)\le\exp(2mh^2)\) at a fixed point by the series inequality \(\cosh y\le \exp(y^2/2)\). Applying this to both tails with \(h=u/(4m)\) gives probability at most \(2\exp(-u^2/(8m))\) for \(|S|\ge u\). With \(u=200\sqrt{m\log N}\), the union bound on a grid of \(N^{32}\) points per coordinate gives probability less than one. The derivative in each coordinate is bounded by \(2mN^{24}\), so passing from the grid to the full cell adds at most one. The stated sup norm bounds follow after multiplication by \(w/e,a_f\), respectively. Fix any such slow signs for now. The following construction is uniform in them.

## 3. Packets for the slow potential

Index directions by \(J=(j_1,j_2)\in\{0,\ldots,N-1\}^2\), and put
\[
   A=\gamma J,\qquad n=\frac{(-A,1)}{\sqrt{1+|A|^2}},\qquad
   T_A y=(y,A\cdot y).
\]
Then \(T_A^T n=0\). We will choose a radius \(\rho_J\) near 1. With \(\rho\in[.99,1.01]\), transverse parameter \(\beta\in[-1/4,1/4]^2\) and \(m\in\mathbb Z^2,\ l\in\mathbb Z\), consider momenta
\[
       \rho n+\kappa T_A(\beta+m)+\Omega l\,{\bf z}.             \tag{O3}
\]
Their offsets from the \(m=l=0\) momentum are reciprocal vectors, since \(\kappa A=\Omega J\). A transfer of type (O2) in the positive direction adds \({\bf e}_d\) to \(m\) and \(i-j_d\) to \(l\). The squared momentum less 1 equals
\[
  \rho^2-1+2\rho n_3\Omega l
                 +\kappa^2|T_A(\beta+m)+\gamma l\,{\bf z}|^2 .
\]
Subtract \(\rho^2-1\) and divide by \(w\). The slow operator in these coordinates is
\[
 \begin{split}
 (\mathcal L f)_{m,l}
   ={}&\big[2\rho n_3 c\, b^{-16} l+
       b^4|T_A(\beta+m)+\gamma l{\bf z}|^2\big]f_{m,l}\\
    &-\sum_{d,i}\sum_{\sigma=\pm1}s_{di}
                  f_{m-\sigma{\bf e}_d,\,l-\sigma(i-j_d)} .      \tag{O4}
 \end{split}
\]
Only the tangent modes with \(i=j_d\) act within the layer \(l=0\).

**Packet assertion.** There is a real bounded continuous function \(E_J(\rho)\), independent of \(\beta\), and unit vectors \(f(\beta,\rho)\), measurable in the parameters, with
\[
 \begin{split}
 &\|(\mathcal L-E_J(\rho))f\|_{\ell^2}\le N^{-10},\\
 &f_{m,l}=0\quad\text{unless}\quad
      |m|_\infty\le\lceil b^{-2}\rceil,\quad |l|\le C_\mu N,\\
 &\left|\sum_{m,l}\overline{f_{m,l}(\beta,\rho)}
                             f_{-m,-l}(-\beta,\rho)\right|\ge1/2 .
 \end{split}                                                     \tag{O5}
\]
The constants, the threshold in \(N\) and all small errors can be taken uniformly in the indices, signs and parameters displayed here.

We prove this to fixed, arbitrarily high accuracy in powers of \(b\). Use Fourier series in \(m\) with basis \(\exp(i m\cdot X)\) on the two-torus with normalized measure. Let \(X_0\) have entries 0 or \(\pi\) so that \(s_{d j_d}\exp(i X_{0d})=1\). Near \(X_0\) put \(y=(X-X_0)/b\) and use functions of the form
\[
    (2\pi/b)\exp(-i\beta\cdot(X-X_0))\,F_l(y).
\]
The prefactor preserves the \(L^2\) norm in these coordinates. We will cut off inside the chart. Before doing so \(\beta-i\nabla_X\) becomes \(b^{-1}D_y\), \(D_y=-i\nabla_y\). Thus the operator in these coordinates has the expansion
\[
       b^{-16}L+\sum_{j\ge0} b^j B_j,\qquad
       L_l=2\rho n_3 c\, l .                                     \tag{O6}
\]
Here the \(B_j\)'s are defined explicitly by expanding
\[
 b^2 |T_A D_y+\gamma l b{\bf z}|^2 F_l
 -\sum_{d,i,\sigma}s_{di}\exp(i\sigma X_{0d})
             \exp(i\sigma b y_d)\,F_{l-\sigma(i-j_d)}              \tag{O7}
\]
in powers of \(b\). The square denotes the sum of squares of the differential operators. All coefficients in (O6) are for a fixed \(N\), holding \(A,\gamma,\rho\) and the signs fixed. The finite-order estimates below justify evaluating at \(b=N^{-\mu}\).

On the \(0,0\) block in \(l\), \(B_0=-4\), \(B_1=0\), and
\[
     (B_2)_{00}=\mathcal H=D_y^T(I+AA^T)D_y+|y|^2.
\]
Write \(F_*\) for the normalized real even Gaussian ground function and \(E_2\) for its energy. For completeness, rotate to diagonal coefficients \(a_1,a_2\) of \(I+AA^T\). Then \(F_*\) is proportional to \(\exp(-\sum y_d^2/(2\sqrt{a_d}))\) and \(E_2=\sum\sqrt{a_d}\). On polynomials times \(F_*\), conjugation by \(F_*\) takes \(\mathcal H-E_2\) to
\[
             \sum_d (-a_d\partial_d^2+2\sqrt{a_d}y_d\partial_d).
\]
In each finite degree space this map is triangular in the monomials, with only the constant on its zero diagonal. By integration by parts its range times \(F_*\) is orthogonal to \(F_*\), so it is invertible on that orthogonal complement in the same finite degree space. All bounds there are uniform for \(1\le a_d\le 2\), by the triangular equations or continuity on a compact set.

**Finite recursion.** Look for a vector and an energy as expansions with coefficients \(f^{[j]}_l(y)\) and \(E_j\), respectively. Take negative subscripts in the order of expansion to give zero. The leading vector is \(F_*\) in layer zero only, \(E_0=-4,E_1=0\). Impose \(\langle F_*, f^{[j]}_0\rangle=0\) for \(j\ge1\). On \(l\ne0\) all coefficients of orders below 16 vanish, and for \(u\ge0\) set
\[
         f^{[u+16]}_l
             =-L_l^{-1}\left(\sum_{j=0}^u
                         (B_j-E_j) f^{[u-j]}\right)_l .           \tag{O8}
\]
On the central layer the coefficient equation in order \(k\ge3\) is
\[
   (\mathcal H-E_2) f^{[k-2]}_0-E_k F_* + R_k=0.                 \tag{O9}
\]
All terms of \(R_k\) are known from the lower orders. In detail, it contains terms with \(j\ge3\) on the central layer except \(-E_k F_*\), using central coefficients through order \(k-3\), and incoming terms from other layers through order \(k\). The latter can already be calculated by (O8) using orders through \(k-16\). Thus take \(E_k=\langle F_*,R_k\rangle\) in the convention linear in the second variable, then solve on the orthogonal complement as above. Orders 0,1,2 are satisfied by the initial choices. Equations (O8)–(O9) define the expansion to every finite order, independently of \(\beta\).

Here are uniform error details. At any fixed order the coefficients are polynomials times \(F_*\) of bounded degree depending on that order. The layer support satisfies \(|l|\le C N\) with \(C\) depending only on the order, since each application of (O7) moves by at most \(N\) in \(l\), and the recursive depth is bounded. In this range \(|\gamma l|\le C\). At each fixed order the sum over \(l\) of the polynomial coefficient norms, and the energy coefficient, are bounded by a fixed power of \(1+\log N\) times a constant. To see the induction, in (O7) a given input layer contributes to a specified output layer in at most four shifts, with polynomial coefficients bounded in each order. Thus an output layer is bounded by a constant times the sum over the input layers, including the fixed-degree differential terms. On nonzero layers (O8) adds a factor bounded by \(C/|l|\), whose sum over the support is \(O(1+\log N)\). On the central layer (O9) uses only fixed-degree Gaussian moments and the bounded inverse just described. Products with lower energy coefficients preserve the asserted form of bound. All coefficients are continuous in \(\rho\), including the inverse factors since \(\rho\ge.99\). These arguments also bound every fixed number of derivatives and polynomial weights in \(L^2(dy)\).

Fix \(M=\lceil 40/\mu\rceil\). Use the energy through order \(M\) and vector through order \(M+16\), computing the latter by carrying the central recursion through order \(M+18\) before truncating. Every coefficient of the residual through order \(M\), including negative orders, vanishes. The norm of the residual on \(\mathbb R^2_y\) summed over the layers is at most
\[
           C_M N (1+\log N)^{C_M} b^{M+1}.                     \tag{O10}
\]
Indeed in each output layer the uncollected powers and Taylor remainders have this bound without \(N\), using
\(\big|\exp(i x)-\sum_{j=0}^M(ix)^j/j!\big|\le |x|^{M+1}/(M+1)!\)
on the real axis and Gaussian moments. There are at most \(C_M N\) output layers, including outputs outside the vector's support.

Insert a fixed smooth even cutoff in \(X-X_0\), equal to one within radius 1 and zero outside radius 2. Extend by zero in the torus chart centered at \(X_0\). The lost tails and derivative terms on the cutoff are smaller than every power of \(N^{-1}\), since they are bounded by polynomials in \(N,b^{-1}\) times \(\exp(-c_1/b^2)\) for some \(c_1>0\). The vector norm tends to one uniformly, since all positive orders are bounded by \(C_M b(1+\log N)^{C_M}\). Its energy is bounded and continuous in \(\rho\). Replacing that energy by its real part increases the residual by at most a factor two, by taking the imaginary part of the scalar product for the self-adjoint operator (O4).

Finally truncate the Fourier series to \(|m|_\infty\le\lceil b^{-2}\rceil\). The resulting error in the graph norm is smaller than \(N^{-12}\) for sufficiently large \(N\). More explicitly, for fixed \(h'\) derivatives in \(X\) up to order \(h'+2\) have square-sum norm at most \(C_{M,h'}(1+\log N)^{C_{M,h'}} b^{-h'-2}\). By Parseval the omitted tail weighted by \(1+|m|^2\) has norm at most this bound times \(C_{h'} b^{2h'}\). In the layer support the coefficients of (O4) cost at most \(C_M N b^{-16}\) on this weighted norm, by the triangle inequality on shifts. Take \(h'>40/\mu+20\). Combining with (O10) and normalizing proves the first two assertions of (O5), with \(E_J\) the real energy just obtained. The leading term in \(X\) for \(-\beta\), reflected by \(X\mapsto-X\), equals that for \(+\beta\), since \(X_0=-X_0\) modulo \(2\pi\), the cutoff and Gaussian are even and the local phase changes sign. Both normalized vectors differ from these leading terms by \(o(1)\) uniformly, and reflection reverses the Fourier indices. This proves the last assertion.

We record also the layer bound
\[
             \|f_{\cdot,l}(\beta,\rho)\|_{\ell^2_m}
          \le C_\mu(1+\log N)^{C_\mu}/|l| \qquad(l\ne0).          \tag{O11}
\]
Indeed the recursion (O8) has this factor \(1/|l|\) at the last step for every nonzero layer, while each input sum is bounded by the polynomial-in-logarithm estimate. Multiplication by the cutoff and Fourier truncation are contractions on each layer, and the normalization is bounded by two.

## 4. Centering and reflection

Choose \(\rho_J\in[.99,1.01]\) solving
\[
                \rho_J^2-1+w E_J(\rho_J)=0 .
\]
A solution exists by continuity and the uniform bound for the energy, and \(\rho_J=1+O(w)\). Write \(a_J=\rho_J n\). Distinct \(a_J\)'s are separated by at least \(\gamma/2\) for large \(N\). Indeed the map \(A\mapsto A/\sqrt{1+|A|^2}\) has derivative bounded below as a positive matrix by .9 on the range of slopes, and \(w=o(\gamma)\). Choose \(Q_J\) by rounding \(2a_J\) to the nearest reciprocal lattice point coordinatewise. Its error has norm at most \(2N^{-20}\). The \(Q_J\)'s are distinct and fulfill the size bound for the sign argument of §2. Use them and their negatives for the fast part of \(V\), with the signs chosen as there. The combined potential obeys \(|V|\le1\).

All the momenta in (O3) for the support in (O5), with \(\rho=\rho_J\), are within \(o(\gamma)\) of \(a_J\). The same holds for the output support after one application of (O4), since the largest transverse shift has size \(\kappa\), and the largest axial shift has size \(N\Omega=c\kappa\). For the vector support itself use
\[
         \kappa b^{-2}/\gamma=b^{18}/c\to0,\qquad
              C_\mu N\Omega/\gamma=C_\mu b^{20}\to0 .
\]
These momenta are well inside \(\mathcal A_+\), since \(|A|\le\sqrt2/8192\) and \(\rho_J\to1\). The reflections about the origin are well inside \(\mathcal A_-\). No fast transfer connects two points in the same one of these sectors, by its axial component. In particular it does not change the compressed operator on either side.

Use an axial range proportional to the fast coefficient in the equation,
\[
       a_*=e a_f=w/\sqrt N,\qquad |s|< a_*/1000.
\]
In particular \(t=o(a_*)\), since \((q-1)(3/2+36\mu)>1\). For \(\beta\in[-1/4,1/4]^2\) take the two base points
\[
       \xi_-=-a_J+\kappa T_A\beta+s{\bf z},\qquad
       \xi_+=\xi_-+Q_J .
\]
At each base point use the same label shifts \(\kappa T_A m+\Omega l{\bf z}\). On the plus side use coefficients \(f_{m,l}(\beta,\rho_J)\) of (O5). On the minus side use \(f_{-m,-l}(-\beta,\rho_J)\). Reflection preserves the slow equation since the signs at opposite frequencies agree. In either case the norm of the compressed operator applied to the packet is at most \(a_*/100\). At the central unrounded momenta this follows from (O5) and radial centering, with error \(w N^{-10}\). The changes of momentum have size at most \(a_*/1000+2N^{-20}\), costing at most three times this on the diagonal, since the momenta have norms tending uniformly to one. These errors total less than \(a_*/100\), and all support statements persist.

The source for the packet maps is the space of momentum amplitudes on the union \(F\) of the minus base point domains \(F_J\). The integrated dimension of this space is
\[
                 |F|= N^2\kappa^2 a_*/2000,                     \tag{O12}
\]
by the Jacobian of the map from \(\beta,s\) and separation of domains. Define \(J_\pm\) by sending an amplitude at each minus base point to its indicated packet, translating the amplitude by the label shifts and, for \(J_+\), also by \(Q_J\). These are isometries. Indeed, within a fixed \(J\) the transverse translates of the \(\beta\)-box are disjoint for distinct \(m\). For the same \(m\) the axial intervals for distinct \(l\) are disjoint because \(a_*=o(\Omega)\). Between different \(J\)'s the supports for either map are disjoint by the separation and \(o(\gamma)\) bounds. The same disjointness of translates for different base point parameters holds for the slow output packets, which use the same shifts with a slightly enlarged index set. Hence the coefficient estimates above are operator estimates
\[
             J_\pm^*J_\pm=1,\qquad \|C_\pm J_\pm\|\le a_*/100.   \tag{O13}
\]
Every translation used in a packet map is a reciprocal vector. Thus the operators are fibrewise, and the source projection has full trace (O12).

## 5. Controlling interference between directions

On the space over \(F\) put \(B=J_+^* V J_-\) and block it according to \(F_J\). Its diagonal block on \(F_J\) is a multiplication of absolute value at least \(a_f/2\). Indeed only \(Q_J\) connects the corresponding two packets, by the separation and \(o(\gamma)\) support sizes. Its translation takes each momentum in the minus-side packet map to the identical offset on the plus side. By disjointness, it cannot also meet another translate of the same base point domain there. The resulting multiplication is the signed coefficient times the scalar product in (O5).

For \(J\ne J'\), at most one fast transfer can connect the minus-side packet map on \(F_{J'}\) to the plus-side one on \(F_J\), since the connecting transfer is within \(o(\gamma)\) of \(a_J+a_{J'}\) and all fast vectors are separated by at least \(\gamma/2\). No slow transfer connects them. Write \(D=|J-J'|\). If a connection exists between packet momentum \(\xi\) on the plus side and momentum \(\xi'\) on the minus side, with axial indices \(l,l'\), then
\[
            \max(|l|,|l'|)\ \ge\ c_2 D^2 b^{-20}                 \tag{O14}
\]
for an absolute constant \(c_2>0\).

To prove this, the separation of the centers and the support bounds imply \(|\xi+\xi'|\ge \gamma D/2\) for all sufficiently large \(N\), using the .9 derivative estimate in §4. Each squared length satisfies
\[
     |\xi|^2 \le 1+o(\gamma^2)+4\Omega |l|,
\]
and analogously for \(\xi'\). In fact the deviation of the center's squared length is \(O(w)=o(\gamma^2)\), the tangent term is orthogonal to the center and has squared length \(O(\kappa^2 b^{-4})=O(w)\), and the axial displacement apart from \(\Omega l\) is \(O(a_*+N^{-20})\). All displacements are \(o(1)\). On the other hand \(|\xi-\xi'|^2=4+o(\gamma^2)\) for every fast transfer. The parallelogram identity gives
\[
       \gamma^2 D^2/4\le o(\gamma^2)+8\Omega(|l|+|l'|).
\]
Since \(\gamma^2/\Omega=c b^{-20}\), this proves (O14), for instance with \(c_2=c/256\).

Restricting either packet map to layers with \(|l|\ge L\), \(L\ge1\), gives operator norm at most \(C_\mu(1+\log N)^{C_\mu}/\sqrt L\), by (O11) and the disjoint translates in §4. Thus by (O14)
\[
        \|B_{JJ'}\|
            \le C_\mu a_f (1+\log N)^{C_\mu} b^{10}/D .
\]
Indeed split off the large layers on the first side, then on the second, using the norm one of the single connecting translation. The remaining block vanishes. Its squared-norm cost, meaning that of the full off-diagonal block, is at most \(|F_{J'}|\) times the square of the displayed norm. The row and column sums of \(D^{-2}\) over distinct indices are at most \(8(1+\log N)\), by shells in the maximum norm in \(\mathbb Z^2\). Summing squared norms and using \(b=N^{-\mu}\) gives
\[
        \|B-B_{\rm diag}\|_{\mathcal T,2}^2=o(a_f^2 |F|).        \tag{O15}
\]

On each fibre avoid the right singular space of the error above \(a_f/8\). By (O15) the integrated dimension lost is \(o(|F|)\), and \(B\) on the remaining subspace is bounded below by \(3a_f/8\). Set
\[
            U_\pm=4 D_\pm^{1/2}J_\pm/\sqrt{a_*}.
\]
They are contractions by (O13), Cauchy–Schwarz and \(t=o(a_*)\). Since
\[
                   U_+^* K U_-=(16/a_f) B ,
\]
the latter compressed operator has norm at least six times the norm of every vector in the indicated subspace. Thus the count for \(|K|\) above 2 is at least its dimension, by intersecting with the preimage under \(U_-\) of the spectral subspace for \(|K|\le2\). Consequently, eventually
\[
      \mathcal T({\bf1}_{(2,\infty)}(|K|))\ge |F|/2
         =\frac{1}{4000}N^{-5/2-76\mu}.                           \tag{O16}
\]
Here \(a_*=w/\sqrt N\) and \(\kappa=N^{-1} b^{20}\). By the choice of \(\mu\), this proves (O1) and the claimed \(e^{5/3+\eta}\) lower bound, including the logarithm in \(e\). This argument applies to the weighted **physical** cross term, independently of which cylindrical model one might use to estimate it.

## 6. What is refuted

The proof refutes a uniform improvement of the full weighted singular count at the indicated window scale, and hence of the mixed-norm cost. One could also use the two caps inside the random sectors of the main proof. There is a fixed positive probability that the translated cube faces all miss the two caps, since the widths in the first two coordinates together are small compared with \(1/128\), the third-coordinate widths are quadratic in the angular radius, and the two poles differ by an integer number of grid spacings. For example each transverse coordinate excludes at most \(2/1024\) of the shift interval of length \(1/128\), and the third excludes at most \(2/1024^2\). All such sectors are within distance \(1/10\) of their poles, so the proof still applies. The example does not challenge a bound at the wider scale \(e^{3/2}\).

**A slow background on the full space.** The same lower bound (O16) holds for
\[
       D_s=|-\Delta-1-eV_s|+t,\qquad
       K_s=eD_s^{-1/2}(V-V_s)D_s^{-1/2},
\]
where \(V_s\) consists of (O2). In fact all the slow output packets used for (O13) were already inside their sectors. Therefore (O13) holds with the full slow operator in place of \(C_\pm\). No slow term occurs in \(B\) in §5. Apply the same contraction argument to \(K_s\) with \(D_s\) on both sides. Its fibres are compact, by the tail argument for bounded spectral intervals in Part II §1 and the weights decaying at infinity. In particular a direct rank estimate of the form suggested in the supplied seed summary could not be extended to powers \(q>5/3\) with a split at \(|\xi|=e^{1/2}\). For this choice of \(\mu\), the slow transfers have length \(O(\kappa)=o(e^{1/2})\), and the fast transfers have lengths tending to two.

The large count uses an axial range of order \(a_*\gg t\). If one used only an axial range of size \(t\) in (O12), the dimension of these particular packets would be of order \(N^2\kappa^2 t=b^{40}t=o(t)\). Thus many exceptional directions in the full weighted count could still have little effect on the spectral density in a thin interval. This proof gives no lower bound on the width of a complete gap.

## 7. Tests and sources

**Numerical.** See check_physical_packets.py and its output for the finite matrix model of (O4), with three grating indices in each transverse family and 3703 Fourier states. I varied the transverse offset, checked the leading Gaussian, off-layer equations and opposite overlap, and tested support and trace estimates. The scaling of the large off-layer spacing was adjustable to stress the approximation. An initial guess of \(8\) divided by the test spacing for the error of the first off-layer elimination was too small in this finite example. The script now tests the exact correction identity as well as an empirical bound with 24. Neither number is assumed in the proof. The additional check_rank_obstruction.py tests the curvature estimate, summability of the off-diagonal errors and the singular counts in finite models. The earlier check_obstruction.py tests the analogous one-way dispersion and the weighted contraction argument. Finite variation in either model does not establish the uniform remainder (O10).

**Proved here / sources.** The motivating example in the supplied seed summary is a single trapped transverse family which obstructs a squared-norm estimate. The construction here uses two indexed families, a finite recursion and a lower bound on rank. It relies on no spectral assertion from that example. The Fourier conventions and elementary trace facts are those of Parts I–II. The necessary oscillator and expansion facts are proved above.
