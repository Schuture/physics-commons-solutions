# A further 3D index bound using two independent resonances

**Proved.** For \(0<\delta\le2^{-100000}\) in both 3D problems the number \(b\) of bands below **any** gap, for any choice of period lattice, satisfies
\[
           b\ \ge\ 2^{-15000}\delta^{-73/29}
                                 \log_2^{-288}(2/\delta).       \tag{Jd1}
\]
The gain in power over \(78/31\) in [sparse.md](sparse.md) is small. The new ingredient is that it suffices, on certain angular scales, to discard directions with **two nonparallel slow resonances**. A single line may be kept throughout the evolution. It leaves one transverse coordinate invariant, permitting a tilted velocity estimate even on fairly large squares. For short times the comparison is made after separating a possibly large exponential of the integrated nonresonant terms.

All statements in §§1–6 are **proved**. I use [index.md](index.md) for the normalizations and (I2), (I9). Other prerequisites are [uniform.md](uniform.md), [transport.md](transport.md), and [sparse.md](sparse.md). The tilted average is related to (G8) in [anisotropic.md](anisotropic.md).

## 1. Scales and geometry

Work with \(V_0=0,\ \|V\|_\infty\le1,\ \delta/2\le e\le4\delta,\ \ell=\log_2(2/e)\) in index.md. Write \(v=v'\) there and \(L_0\) for the shortest direct length in the normalized coordinates. Define
\[
 \begin{split}
 z_*&=e^{1/174},\quad r=z_*^{118},\quad X=z_*^{112},
              \quad J=z_*^{113},\quad Y=z_*^{111},\\
 \kappa&=1+v/L_0^3,\qquad G=z_*^{292}\sqrt\kappa,\qquad
                         t=2^{1800}\ell^{48}G .                  \tag{Jd2}
 \end{split}
\]
Here \(z_*<2^{-570}\). We may assume \(v\le z_*^{-438}\), since otherwise (Jd1) follows from \(b\ge v\) in index.md. That proof also gives
\[
       L_0\ge 2^{-502} z_*^{-145},\qquad
       \kappa\le2^{1510} z_*^{-3},\qquad
                 2^{1500}\ell^{48} e^2\le t<e .
\]
For the last inequality use \(\ell^{48}\le z_*^{-2}\), which follows at the stated endpoint and then by monotonicity. Our objective is (I2) at \(t\). The argument only changes the treatment of opposite signs at angular widths \(J\le R\le X\).

For a spherical direction \(\omega\), say that a nonzero reciprocal vector \(q\) is selected if
\[
           |q|\le16Y,\qquad
             |\omega\cdot q|\le 2^{26} Y^3/|q| .                \tag{Jd3}
\]
The fraction \(P_2\) of directions selecting two nonparallel vectors satisfies
\[
          P_2\le 2^{160}\ell^2\kappa (vY^4)^2
                         \le 2^{160}\ell^2\kappa z_*^{12}.       \tag{Jd4}
\]
The same bound holds with \(2^{27}\) in (Jd3).

Here is a lattice proof. Write \(\rho\) for the shortest reciprocal length. For the number of vectors of length at most \(Q\) with sine of the angle to some fixed line at most \(\theta\), \(0<\theta\le1\), an upper bound is
\[
            2^{20}v\max(Q,1/L_0)\max(\theta Q,1/L_0)^2 .        \tag{Jd5}
\]
Indeed take an orthogonal box with half-sides \(1/16\) times the reciprocals of the maxima on the right, the first axis along the line. It embeds without overlap on the direct torus by its diameter. On the box every such exponential has real part at least \(1/2\) since the phase magnitude is at most \(3/16\). Sum the squared integrals using the orthogonal Fourier exponentials on the direct torus, with cell volume \((2\pi)^3v\), as in §5 of sparse.md.

Taking \(Q=1/L_0\), \(\theta=1\) in (Jd5) and including all multiples of a shortest reciprocal vector through that length gives \(\rho\ge2^{-20}L_0^2/v\) (if the length is less than \(\rho\), count the zero multiple). Thus \(\rho\ge2^{-1030}z_*^{148}>Y^{3/2}\). Also for nonparallel \(q,q'\),
\[
            |q\times q'|\ge L_0/(2\pi v).
\]
In fact for direct basis \(B\) the cross product of \(2\pi B^{-t}n,2\pi B^{-t}m\) is \((2\pi)^2 B(n\times m)/\det B\), by the scalar triple product.

We have
\[
       \sum_{0<|q|\le16Y}|q|^{-2}\le 2^{31}\ell vY .             \tag{Jd6}
\]
For dyadic upper ends \(Q\ge1/L_0\) through \(32Y\) use (Jd5), costing at most \(2^{22}v Q\) per shell. For smaller lengths their total cost is at most \(2^{20}v/(L_0^3\rho^2)\le v Y\), by the bounds above. In the last comparison \(2^{60}v^2/(L_0^7Y)\le 2^{3574} z_*^{28}\).

Fix \(q\) and a dyadic range \(Q/2<|q'|\le Q\le32Y\), with \(0<|q|\le |q'|\). For nonparallel pairs denote the sine by \(\theta'\). If \(Q\ge1/L_0\), sum \(1/\theta'\) for \(\theta'\ge1/(L_0 Q)\) by dyadic upper ends \(\theta\) starting at 1 and decreasing, using (Jd5). This costs at most \(2^{23}v Q^3\). For smaller sines, use their count at most \(2^{20}v Q/L_0^2\) times the bound \(2\pi v Q^2/L_0\) on the reciprocal sine. The sum is thus at most \(2^{25}\kappa v Q^3\). If \(Q<1/L_0\) use just \(2^{20}v/L_0^3\) times that reciprocal sine bound. Divide these estimates by \((Q/2)^2\), and sum at most \(2\ell\) shells down to \(\rho\). This gives
\[
             \sum_{\substack{|q|\le |q'|\le16Y\\q'\not\parallel q}}
                       \frac1{|q'|^2\theta'}
                         \le 2^{35}\ell\kappa vY ,
\]
using \(1/L_0\le Y\) in the small shells.

Two spherical slabs of half-widths \(a,b\) in unit normal coordinates have intersection of area fraction at most \(32ab/\theta'\) for their normal sine \(\theta'>0\). If either width exceeds \(\theta'/4\) use the other slab alone. Otherwise use the plane coordinates along the first normal and the perpendicular component of the second. The two coordinates have moduli at most \(1/4,1/2\), so the two sphere sheets together have surface density at most four and the planar area is \(4ab/\theta'\). Applying this to (Jd3) with \(a=2^{27}Y^3/|q|^2\), \(b=2^{27}Y^3/|q'|^2\) proves (Jd4) by (Jd6) and the last sum.

## 2. The evolution on squares with at most one selected line

Use a pair chart of uniform.md with opposite signs, ordered with output \(+\). Take a grid of transverse squares of side \(Y\) with reference centers \(c\in Y\mathbb Z^2+\theta\), \(\theta\) uniform over one square. For output use centers \(c+\eta\), for input \(-c+\eta\), with a common independent \(\eta\) of norm at most \(Y/10\). The actual shifts are marginally uniform modulo the grid for each side. For the moment \(\eta\) can also be fixed. As in (T1), impose the full disk before pinching to these grids. We only need squares with \(|c|\le .78\), entirely inside that disk.

At each such \(c\) apply (Jd3) at \(\omega_+(c)\), hence also at the opposite direction \(\omega_-(-c)\). Call the pair good if all selected vectors are collinear, including an empty selection, and bad otherwise. The union of the actual bad squares on each side has area at most \(4\pi\) times (Jd4), by the enlarged version of (Jd3). Indeed all graph directions in those squares lie within chord length \(4Y\) of the test direction or its opposite. Changing the left side of (Jd3) by at most \(4Y|q|\) fits the enlargement.

For a good pair retain on each square **all** potential transfers parallel to the selected line, dropping all nonzero transfers if none is selected. Denote the compressed perturbation without \(e\) by \(B'\), and the corresponding full one on the square by \(B\). Retention is block pinching by the cosets of the line on the reciprocal labels. In particular both norms are at most one, and \(B'\) preserves the transverse coordinate perpendicular to the projected line. The rules are independent of \(\eta\). For a bad pair we will use zero perturbation in the comparison model. All conventions here are measurable, for instance by ordering the countable vectors before selecting a representative, and the number of eligible vectors in (Jd3) is finite.

Let \(U\) denote the full one-sign grid evolution in the interaction representation, and \(U'\) the comparison grid evolution. On the sum of the good squares we claim, for increments on intervals of length \(0<S\le r^{-2}\),
\[
    \mathbb E\|(U_I-U'_I)_{\rm good}\|_2^2
                       \le2^{230}\ell^5 e^2 (S/Y+Y^{-3}) .     \tag{Jd7}
\]
Here and in §§2–5 the transverse norms are those of (P4) for the indicated operators, and time conventions are those of §§4 and 8 of uniform.md.

### 2.1. Free integrals

Write \(F=B-B'\) on the good squares. On a given square extend the unpinched factors to the disk of radius \(8Y\) at its actual center, keeping the same transfer masks and the restriction \(|u|\le 2Y\) on transverse transfers \(q=(u,v_q)\). In this section \(v_q\) denotes the axial coordinate, distinct from the volume \(v\). This extension permits reversing the two steps of a commutator. For fixed sign, the enlarged disks have overlap at most \(2^{10}\). The detuning of (S4) for every retained **difference** transfer in \(F\), on this enlarged disk, satisfies
\[
  |\Delta|\ge
     \begin{cases}
       2^{24}Y^3/|q|,&0<|q|\le16Y,\\
       |q|/2,&|q|>16Y .
     \end{cases}                                                 \tag{Jd8}
\]
In the first case the linear detuning at the reference is at least \(2^{26}Y^3/|q|\), as in (Js5), since the transfer was not selected. Passing to a difference on the enlarged disk costs at most \(32\cdot12Y|q|\). In the second case use \(|u|\le2Y\) and \(|\nabla d|\le2\).

Take intervals inside a common range of length \(s\ge1\), translated into \([0,s]\) by free conjugation. For \(s\ge Y^{-1}\) use dyadic groups of **full** transfer length starting with \(Q=1/s\), including all smaller lengths, and ending at the first \(Q\ge16Y\), including all remaining transfers in this last group. A step still has \(|u|\le Q\). The last group can include arbitrarily large axial steps. With \(\nu_Q^2=\sum_{\rm group}|V_q|^2\), an integrated free conjugate in this group, denoted by \(B'_Q\) or \(F_Q\), satisfies
\[
 \|B'_Q\|_2,\ \|F_Q\|_2\le2^{20}\nu_Q\sqrt{s/Q},\qquad
                   \|F_Q\|_2\le 2^{20}\nu_Q Y^{-3/2}.           \tag{Jd9}
\]
The norms here may use the direct sum over good squares of the enlarged disks. For the first estimate use the slope and perpendicular length from (S8) if \(|u|\ge |q|/16\) and \(Q>1/s\), with the overlap bound. Otherwise use the time bound on the bottom, or \(|\Delta|\ge |q|/2\) if \(|u|<|q|/16\). In this last case \(1/Q\le\sqrt{s/Q}\). For the second estimate the latter detuning bound suffices since \(|q|\ge\rho>Y^{3/2}\) on \(F\). For \(|u|\ge |q|/16\) use the slope at least \(|q|/16\) and (Jd8). The integral of \(4/y^2\) on \(|y|\ge b\) is \(8/b\), leaving a bound \(C/Y^3\) on the line. These arguments also handle a group straddling \(16Y\). They give \(\|F_I\|_2\le 2^{22}\ell Y^{-3/2}\) for the full free integral in any interval of length up to \(r^{-2}\), using the time bound for shorter intervals \(s<1/Y\).

For two intervals within this range \(s\), and \(G_1,G_2\) equal to \(B'\) or \(F\), the free integrals **pinched to the actual good squares** satisfy
\[
 \mathbb E\|[G_{1,I_1},G_{2,I_2}]\|_1
       \le 2^{140}\ell^2
       \begin{cases}
           s^{3/2}+s/Y,&G_1=G_2=B',\\
           s/Y,&\text{at least one }F .
       \end{cases}                                                \tag{Jd10}
\]
If \(s<1/Y\) the mass and time bound \(2^{10}s^2\) suffices. For \(s\ge1/Y\), on groups \(Q,R\) before pinching, with endpoints in the original squares, use the proof of (R6), with (Jd9) for the two factor estimates. More explicitly the product of the bounds in (Jd9) gains
\(2^{40}\min(1,sQR)\). For \(sQR\ge2^{-14}\) use the direct product estimate. Otherwise on a polydisk of radius \((2^{12}sQ)^{-1}\) in each coordinate the detuning changes by at most \(1/(16s)\), and the estimates of (Jd9) continue to hold with \(2^{30}\) in place of \(2^{20}\) by the proof of (S8). This gives coefficient costs \((2^{12}sQ)^j\) at order \(j\). In the product expansion against steps at most \(R\), sum with \(j+1\) multi-indices at that order and \(2^{12}sQR<1/4\). The frame replacement costs \(2^{12}(Q+R)\le2^{13}sQR\) in relative factors as in (R6). All transfers in the expansion still have transverse length at most \(2Y\), so both orders are inside the enlarged disk and all the line masks are unchanged. Use the same computations first for bounded Fejér approximations and pass by square sums.

For two \(B'\) entries use \(\min(1,sQR)\le\sqrt{sQR}\) to get the \(s^{3/2}\) bound. When the second group is \(F\), use
\[
          \sqrt{s/Q}\ Y^{-3/2}\min(1,sQR)
                               \le 6s/Y
\]
since \(R\le32Y\). For the intermediate points lost on pinching, insert the \(\min(Q,R)\)-neighborhood of a grid edge in both factors as in §4.2 of uniform.md. The probability is at most \(4\min(Q,R)/Y\). Even though the line masks depend on the grid, they restrict instantaneous entries in a square sum, so discard the good selection and the masks and allow overlap \(2^{10}\) on the enlarged disks. With the first estimate of (Jd9) this gives a contribution bounded by \(2^{70}s/Y\) per group pair. Sum over at most \(4\ell\) groups per side. This proves (Jd10).

## 3. Relative comparison on good squares

On these squares let \(F_I\) denote the integral of the free conjugates of \(F\). Put
\[
       Z_I=\exp(i\sigma e F_I),\qquad
       Z'_I=\exp(i\sigma e B'_I).
\]
The first bound of (Jd10) and the recursion of §4 of uniform.md give
\[
    \mathbb E\|U'_I-Z'_I\|_1
           \le 2^{150}\ell^3 e^2(s^{3/2}+s/Y),
                 \qquad s=|I|\le r^{-2}.                        \tag{Jd11}
\]
Use the direct \(2^{10}e^2s^2\) estimate below length 1 and at most \(4\ell\) levels. To compare with the full potential consider
\[
                   D_I=\|U_I-Z_I U'_I\|_1 .
\]
At a split into halves 1,2,
\[
 D_I\le D_1+D_2+\|[U'_2,Z_1]\|_1
                                  +(e^2/2)\|[F_2,F_1]\|_1 .
\]
Indeed after substituting the two products, commute \(U'_2\) past \(Z_1\) and use the exponential comparison of §4 there. The first new term with \(U'_2\) replaced by \(Z'_2\) is bounded by \(e^2\|[B'_2,F_1]\|_1\). Two applications of the exponential commutator inequality give this bound. The error of that replacement is at most either of
\[
         2\|U'_2-Z'_2\|_1,\qquad
      2e\|U'_2-Z'_2\|_2\|F_1\|_2 ,
\]
the second by subtracting identity from \(Z_1\). For \(s\le Y^{-2}\) use the first bound and (Jd11). For \(s>Y^{-2}\) use the second one with (Jd9), (Jd11), the norm bound of two on the unitary difference and (P4). Since \(s^{3/4}Y^{-3/2}\le s/Y\) in this case, the expected error in either case is at most \(2^{155}\ell^4 e^2s/Y\). Together with (Jd10) this gives \(\mathbb E D_I\le 2^{161}\ell^5 e^2 s/Y\) after summing over levels. On short leaves of length at most 1 this follows directly to second order by subtracting the common linear term, at cost at most \(2^{12} e^2 s^2\). Finally,
\[
       \|U_I-U'_I\|_2^2\le 4 D_I+2 e^2\|F_I\|_2^2
\]
by (P4) and the exponential estimate. This proves (Jd7). In particular no smallness of the operator norm of the exponential phase was required in the recursion.

For later use on a sector \(I_i\), compare the actual one-sign evolution with the comparison grid evolution \(U'\), with zero perturbation on bad squares. Use these comparisons only at endpoints restricted to the sector, with free groups intertwined as in (S15). By (T1) for the ordinary grid and for the coarse sector partition on the disk, (Jd4), (Jd7), the root expected square of an endpoint error is at most
\[
       2^{330}\ell^{10}
             \left( e\sqrt{s/Y}+eY^{-3/2}
                              +\sqrt\kappa\,z_*^6\right).         \tag{Jd12}
\]
Indeed compare first to the ordinary grid by two applications of (T1), with the common full disk in between. Its time condition holds since \(s\le r^{-2}\). The restricted input lands in the indicated squares. On bad squares use the norm two of the difference times the square root of the trace mass, at most twice their area in trace. The marginally uniform grid shifts suffice in these estimates. Increments on translated time intervals have the same norms by free conjugation. All statements include the two Maxwell components.

## 4. A band with \(J\le R\le X\)

We use precisely the nonbottom mask \(\chi_R\) of (R3), with \(R\) in place of \(\phi\) and bottom \(r\). Our notation here is \(p,p'\) for input and output, \(u=p'-p\), \(m=p+p'\). Thus \(R/2\le |m|\le2R\). The time horizon for each pair of spectral windows with maximum width \(\lambda_0\) is
\[
              T=\min(r^{-2},1/(4\lambda_0)).
\]
Compare the integrals as in (S14)–(S15), with the restrictions to the actual sectors at the two ends. In particular before time integration we can extend the signal without the sector indicators, provided the two endpoint restrictions recover the desired signal exactly. The estimates here are for \(0<s\le T\).

### 4.1. Assigning transfers to centers

Choose a uniform translation \(\theta\) of a square grid of side \(Y\). Take also the 255 shifts obtained by adding multiples of \(Y/16\) in each coordinate modulo \(Y\), using all 256 translates together. Each has the required marginal law. Weight a transfer at each center \(c\) by
\[
                 \prod_{l=1}^2(1-16|u_l/2-c_l|/Y)_+ .
\]
These weights sum to one over the finer grid, with at most one nonzero weight within any one color. We call this the assignment, so \(|u/2-c|_\infty\le Y/16\) for an assigned transfer. For fixed color (one of the 256 shifts), use the coarse squares of side \(Y\) for those centers. For the actual signal \(|c|\le.78\). Keep all these centers before adding any translation \(\eta\). With the band restriction,
\[
        |p'-c|_\infty,\ |p+c|_\infty\ \le Y/16+R\le Y/8 .
\]
Thus an extended signal with just these transfer restrictions, the angular masks and the original two frame factors, is supported in the interior of the corresponding square pairs for all the small shifts in (Jd12). All assigned signals are bounded operators for fixed scales. The tent multipliers in \(u\) have integrable Fourier inverses also after translation, and the angular masks below are smooth compactly supported multipliers of \(m\) after multiplication by \(\chi_R\). Use the left and right phase representation in (R3) and a finite sum over centers.

Choose orthogonal unit transverse coordinates \(x,y\) for each \(c\), with \(y\) perpendicular to the transverse projection of the selected line in a good pair. When the projection vanishes, or on a bad pair, use any fixed coordinates. In this section \(m_x,m_y\) are the components of \(m\) in these coordinates. Put
\[
                           L=2^{-16} R^2/X .
\]
In particular \(L\le2^{-16}R,\ L\ge2^{-16} z_*^{114}\), and \(Y^2\le2^{-200}L\). Split off the narrow piece with \(|m_y|\le2L\) by the multiplier \(\psi(|m_y|/L)\) of (R3). On the rest use smooth differences of these cutoffs doubling the width through the first \(Z\ge 2R\). Each such piece has \(Z/2\le |m_y|\le 2Z\), \(2L\le Z\le4R\). We refer to these as the wider pieces. In particular the split is an identity on the original band. The assignment and the coordinates have been fixed using only \(\theta\).

### 4.2. The narrow piece

For this piece use the independent fine-square evolution with the **full potential** as in (T10), with square side \(a'=2^{-24}R\) and independent uniform translation. Its integral \(Y_f(s)\), on the unions of squares meeting the sectors, satisfies
\[
      \mathbb E\|Y_f(s)\|_2^2\le 2^{160} s L/R .                 \tag{Jd13}
\]
Here and below we can estimate each color separately. To verify the gain \(L/R\), condition on \(\theta\). For a fine pair of squares, as its translation varies, there is at most one coarse center \(c\) of that color with which the pair can meet the signal. Indeed the output lies within \(Y/8\) of \(c\) and all possible outputs of this square have diameter at most \(4a'\). The velocity along the \(x\)-coordinate of this \(c\) has absolute value at least \(R/8\) with fixed sign throughout a contributing pair, including its translations in a rectangle of half-sides \(a'\) in the chosen coordinates. To see this for the free difference use \(f(p)=p/d(p)\) and \(x\cdot(f(p')+f(p))\). Since \(|m_x|\ge R/3\), \(|m_y|\le2L\) at a contributing point, integrate the derivative of \(f\) from \(-p\) to \(p'\), using \(I\le f'\le32I\). The slack covers a further change by \(32\cdot16a'\) even on complex shifts of length \(2a'\) along \(x\), by (S8) and diameter bounds. The perturbation costs at most \(2^{13}e\). All squares in the calculation are interior to the disk for all translations, and the pair selection can be enlarged to all possible such pairs before the contour estimate.

Apply (R21), in its fixed-square form as in (T10), translating along this \(x\) coordinate. The extra narrow cutoff is unchanged during this translation, since \(m_y\) is fixed. The bounds on the source and derivative are therefore the ones in (R21) with \(\phi=R\). For more detail on summing the estimates, keep the perpendicular translation \(\xi\in[-a',a']\) fixed for each pair in its chosen coordinates. The mass used along that diameter is the integral of \(|V_q|^2\) over the untranslated fine pair for the assigned transfers, cut to
\[
                    |m_x|\le 4R,\qquad |m_y+2\xi|\le 2L
\]
in untranslated coordinates. For each \(q\) the assignment determines a unique \(c\), hence the same two axes in all these integrals. The fine domains are disjoint at fixed \(q\). Consequently the sum of these masses for fixed \(\xi\) is at most \(16RL\), using the area factor four of the map \(p\mapsto2p+u\), and Parseval. The diameter integrals cost at most \(2^{54}s/R\) times the masses as in (R21) before averaging in the second coordinate. Integrate over \(\xi\), divide by \((a')^2\), and obtain (Jd13). This explains why differentiating an angular mask at scale \(L\) does not cause a loss here.

The endpoint comparisons to the actual sectors for this fine grid cost at most \(2^{265}\ell^8 e\sqrt{s/R}\) each in root expected square by (T1), as in (T13). Thus a split with half-length \(s\) in (S15) costs in expected first norm at most
\[
               2^{350}\ell^8 e s\,\sqrt L/R
                       \le 2^{350}\ell^8 e s\, z_*^{-56}.       \tag{Jd14}
\]

### 4.3. The wider pieces

Take one piece of width \(Z\). Use instead the paired grids of side \(Y\) and the comparison model of (Jd12). Take an independent common shift \(\eta\) uniform on a square of side \(h=2^{-30} Z\) centered at zero. The estimate for this integral \(Y_g(s)\) is
\[
         \mathbb E\|Y_g(s)\|_2^2
                      \le2^{170}\min(s R/Z,\,s^2 R Z).          \tag{Jd15}
\]
The second bound follows directly from unitarity and the support area for each transfer. We verify the first by translating the paired square domains together with \(\eta\). The grid unitaries preserve the squares. Moreover the comparison generator on each square preserves the \(y\) coordinate of the transverse momentum, including on bad pairs where it is free. Hence in the kernel Hilbert space (P7) the two \(y\) coordinates of a pair of momenta are preserved separately. This follows directly for each entry of left or right multiplication, since the retained transverse transfers have zero \(y\) component.

Work on the two invariant parts with \(m_y\ge Z/4\) or \(m_y\le-Z/4\) in **untranslated** variables. These cover the moving source on the enlarged diameter and rectangle, since \(|m_y|\ge Z/2\) on the actual support. Write \(A=f'(c)=-\nabla^2d(c)\) in the \(x,y\) coordinates. Use the unit direction of
\[
                       b=(-A_{12}/A_{11},1)
\]
or its negative for the averaging coordinate, choosing the sign of \(m_y\) of the invariant part. Thus \(b\cdot A(1,0)=0\), \(b\cdot A(0,1)\ge1\) by \(A\ge I\), and \(|b|\le 33\). Throughout the square pair,
\[
             f(p')+f(p)=A(p'+p)+O(2^{14}Y^2)
\]
with absolute error at most \(2^{14}Y^2\) in untranslated variables, by \(f(-c)=-f(c)\), \(f'(-c)=A\) and \(\|\nabla^3d\|\le2^{10}\). This is valid even for momenta far from the signal, a point needed when applying (P7) on this subspace. The free derivative along the chosen direction is therefore at least \(Z/132-2^{14}Y^2\). In the analytic diameter argument of §7.1 of uniform.md the change in derivative costs at most \(32\cdot 8h\) and the perturbation costs at most \(2^{13}e\). Indeed the line restriction acts by a fixed norm-one pinching, independent of \(\eta\), and only the bounded frame factors are continued. Thus the real part of the derivative on the complex half disk of radius \(2h\), with the perpendicular translation of modulus at most \(h\), is at least \(Z/256\).

Use the contour proof of (R21) with this lower derivative. The support for each \(q\) is covered on this rectangle by the untranslated restrictions \(|m_x|\le4R,\ |m_y|\le4Z\). The mass, defined by integrating \(|V_q|^2\) on these sets in the square pairs with the transfer assignment, sums to at most \(16RZ\) by disjointness and the area calculation of §4.2. The source and its derivative along a real diameter have second norms at most \(2^6\) and \(2^{16}/Z\) times the square root of the mass, by the frame and cutoff bounds and \(Z\le4R\). Thus the same fixed-vector and moving-vector estimates give expected square at most \(2^{64}s/(hZ)\) times the mass. This includes both invariant parts. Summing gives (Jd15).

Apply (S15) at the endpoints with (Jd12) and (Jd15). Apart from the common factor \(2^{420}\ell^{10}s\), the additional first cost is at most
\[
      e\sqrt{R/(YZ)}+e Y^{-3/2}\sqrt{RZ}
                                 +\sqrt{\kappa}\,z_*^6\sqrt{RZ}
                       \ \le\ 2^{12} e z_*^{-56}\sqrt\kappa .   \tag{Jd16}
\]
For the first term use \(Z\ge L=2^{-16}R^2/X\), \(R\ge J\) and \(X/(YJ)=z_*^{-112}\). For the second use \(2R/Y^{3/2}\le 2 z_*^{-54.5}\). For the third use \(R\le X=z_*^{112}\), \(e=z_*^{174}\). All these comparisons use the unitaries of the model on the full disk, with the angular indicators imposed only at endpoints. In particular, at time zero the sector restriction of the extended signal recovers exactly the corresponding piece. On the unused squares we can choose zero perturbation.

For either comparison, at lengths below 1 one may stop with a direct first-norm cost at most \(2^{14} e s^2\). Indeed the instantaneous matrix in the transverse second norm is bounded by 8 by the entry masks and the bounded area, and the bounded perturbations have norm at most \(e\). Compare with free conjugation on each space and then apply the finite trace bound after restriction to the sectors.

## 5. Completing the count estimate

Use (R4), with the time \(T\) above. In (Jd13) and (Jd15) the squared estimate at \(T\) costs at most
\[
          2^{180}\frac{e^2}{\lambda_0 T}
                 \max(1,R/Z)
\]
in weighted square on a piece. We need to account for the possible factor \(R/Z\) when \(\lambda_0 T<1/4\). In the range \(J\le R\le X\) use instead
\[
                    T_R=\min(r^{-2} X/R,\ 1/(4\lambda_0))
\]
for all the pieces of the band. The endpoint estimates (Jd7)–(Jd12) remain valid through \(s\le r^{-2} X/J\). In detail, this time is at most \(z_*^{-237}<2^{-100} e^{-2}\). Thus the number of dyadic groups and time levels in (Jd9)–(Jd11) stays bounded by \(4\ell\), and (T1) still applies. These are the only uses of the horizon in those estimates. Equations (Jd13)–(Jd16) were obtained at individual split times under the same condition. We therefore have per piece
\[
  \frac{e^2}{\lambda_0 T_R}\max(1,R/Z)
       \le 2^{18}e^2 (X/J+r^2/t)
       \le 2^{20}G .
\]
Indeed \(R/Z\le 2^{16}X/R,\ X/J=z_*^{-1}\), and \(er=z_*^{292}\). The first costs in (Jd14) and (Jd16), summed over a time subdivision of at most \(4\ell\) levels and multiplied by \(8e/T_R\), cost at most \(2^{440}\ell^{11} G\) per piece. The direct short-time costs are included here.

The remaining bands need only previous estimates.

* The direct bottom signal at \(r\) has weighted squared cost at most \(2^{10}e^2r^2/t\) by (P6).
* For \(r<R<J\), use (Js4) with its parameters \(r,H\) equal to \(r,X\) here. In that argument the time interval can be any \(S\le r^{-2}\) and \(S\le1/(4t)\) for this \(t\). Indeed its proof through §3 uses \(t\) only to stay within the horizon of (T1). The hypothesis \(2^{40} e\le r\le X\le2^{-80}\) holds, and the fraction \(P\) in (Js2) satisfies \(P\le2^{12}v X^4\le2^{12}z_*^{10}\), by the ball test of §5 there and \(L_0>2/X\). Use \(T=\min(r^{-2},1/(4\lambda_0))\) as in §4 of that proof. For these bands in the product with (S15) keep the factor \(R\) at the bad directions, since the middle signal integral costs at most \(2^{65}\min(\sqrt s,s R)\). Thus the extra cost per split is at most \(2^{400}\ell^{10}s(e/\sqrt X+R\sqrt P)\). Here \(R\sqrt P\le 2^6 z_*^{118}\), and \(e/\sqrt X=z_*^{118}\).
  Hence the weighted first cost is bounded by \(2^{425}\ell^{12} G\), and the weighted squared one by \(2^{145} e^2(1+r^2/t)\) as there.
* For \(R>X\), again use §4 of sparse.md with \(H=X\), the usual sharp-square estimate of (T10). This costs at most \(2^{425}\ell^{12}G\) in either weighted estimate since \(e^2/\sqrt X=z_*^{292}\).
* Equal signs are covered by (T9) with time \(1/(4\lambda_0)\), at most \(2^{455}\ell^{16}e^2\) in each cost.

There are at most \(2^8(4\ell)^4\) pieces including colors, bands, angular widths and spectral windows. Sum the first costs and the square roots of the squared costs. We get (R2) with both expected costs at most \(2^{520}\ell^{26} G\) and the usual tail \(4e/\sqrt t\). As in §4 of sparse.md, apply the chart comparison (S18) and the change of weights at thresholds \(2^{-80}\ell^{-2},2^{-100}\). The diagonal cost there is unchanged since \(G\ge e^2\). The graph maps cost at most \(2^{265}\ell^{15}e^2\) in expected integrated rank each and the cross terms before that substitution cost at most \(2^{750}\ell^{26} G\) with norm part at most \(2^{-100}\). Indeed the squared costs acquire at most a factor \(2^{206}\), the first costs \(2^{103}\), and \(e/\sqrt t\le 2^{-900}\ell^{-24}\). The small parts therefore have overall norm at most \(2^{-26}\) and the summed expected rank is at most \(t/8\), also with the final weights enlarged to \(16t\). This proves (I2).

## 6. Converting to an index

Use (I9) with this \(t\) and the shortest direct period. If
\[
                 L_0<2^{-1001}\ell^{-24}z_*^{-146}\kappa^{-1/4},
\]
then both lengths \(L_0,2L_0\) are at least \(2^{10}\), at most \(2^{-1000}\ell^{-24}z_*^{-146}\kappa^{-1/4}\), and satisfy \(eL\le2^{-100}\). Multiplying (I9) by \(L^2\) at either length gives the upper bound
\[
               2^{60+1800-2000}
                    +2^{320-2000} z_*^{56}\ell^{-44}<2^{-8},
\]
contradicting the two-length lower bound of §4 of index.md.

Since \(v\le z_*^{-438}\), writing \(u=L_0 z_*^{146}\) we have \(\kappa\le1+u^{-3}\). If \(u<1\), the lower bound on \(L_0\) just proved gives \(u\ge2^{-1002}\ell^{-24}u^{3/4}\). Thus in all cases \(L_0\ge2^{-4008}\ell^{-96}z_*^{-146}\). Packing balls of half that radius and dividing by \((2\pi)^3\) gives
\[
          v\ge2^{-12040}\ell^{-288}z_*^{-438}.
\]
This implies (Jd1), since \(b\ge v,\ e\le4\delta,\ \ell\le2\log_2(2/\delta)\) and \(438/174=73/29\).

## 7. Checks and limitations

**Numerical.** The script check_double.py and recorded output test skew lattices, the reciprocal cross product, pairs of spherical slabs, the weighted sine sums, the product recursion with a separated exponential, pinching to a line, the translated velocity, and the balances. See also the checks of (R6), (T10), (G8), (Js4) and (I9). The extension of the time horizon in §5 is needed for the second-norm cost of a wider piece. Using only the basic horizon there loses a factor up to \(2^{16}X/J\).

**Heuristic / failed routes.** Merely omitting nonselected transfers by Duhamel with the unweighted norm incurs an order \(eS\) error. The mixed commutator after factoring off the exponential is essential here. When there are two independent selected vectors, the one exactly conserved coordinate may be lost. The calculation uses a quantitative lattice restriction on this set, and leaves the upper power for widths in arbitrary volumes unchanged.

**Sources.** Only the operator background specified in NOTES.md and the linked proofs in this submission are required.
