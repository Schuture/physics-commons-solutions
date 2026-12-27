# Two twist sequences force the Wick solution

## 1. Scope of the obstruction

**Proved.** Fix $1/2<s<3/4$. Assume unitary identical-scalar block data as in [SPIN.md](SPIN.md) §1 with unit identity, reflection positivity, radial convergence in the open disk, and full crossing. If the nonidentity primary support has
\[
      \frac{D-\ell}{2}\ \in\
       \left(\tfrac12+\mathbb Z_{\ge0}\right)
       \ \cup\ \left(s+\mathbb Z_{\ge0}\right),                        \tag{R1}
\]
then
\[
                  G(u,v)=1+u^s+(u/v)^s .
\]
In particular **a stress term is impossible**, even with no restriction on how many of the above scalars can occur. The result allows infinitely many currents and imposes no spin cutoff.

**Proved consequence.** In this external range, full identical-scalar crossing with positive stress requires **at least three classes of nonidentity twists modulo two**. Indeed stress supplies class one and (S2) of SPIN supplies twists approaching $2s$. With only finitely many classes, $2s$ must belong to one of them. With just these two classes unitarity gives (R1). The theorem itself does not use SPIN.

**Relevance to N3.** One way to try to promote the finite-order counterexamples near $e=2s$ to full crossing is to insert an entire set of twists $1,3,5,\ldots$ in addition to the Wick twists. This permits the low twists at every sufficiently large even spin required by (S1), even with an unlimited number of conserved currents. The obstruction here rules out the entire ansatz including its high-spin and high-energy parts. Allowing general dimension shifts makes the problem different, and the theorem does not rule that out.

**Prior work.** Compare Penedones, Silva and Zhiboedov, [arXiv:1912.11100](https://arxiv.org/pdf/1912.11100), (30), (33)–(37), regarding subtractions, strips of convergence and polynomial boundedness. In particular their discussion following (33) flags the need to justify a bound. Here I give the estimates in the special situation (R1). There is no assumption of a Mellin representation, of polynomial growth on another sheet or of an inversion formula in spin. The simple pole structure matters.

## 2. The two projections

**Proved.** Put $h=1/2$, $\nu=s-h$ and define a subtracted correlation
\[
       F(u,v)=u^{-s}(G(u,v)-1)-1-v^{-s},\qquad
       u=zw,\quad v=(1-z)(1-w).
\]
We first explain the functions and branches used in the proof. For positive $u,v$ we have
\[
  F(u,v)=F(v,u)=v^{-s}F(u/v,1/v)=u^{-s}F(1/u,v/u).                \tag{R2}
\]
The continuations through real Euclidean configurations are understood. More explicitly, for $0<z,w<1$ use crossing, and for a conjugate pair use crossing by the identity principle in the two cut planes. If both roots are real negative use direct radial evaluation. If both are real greater than one use the crossed evaluation at $1-z,1-w<0$. These cases exhaust the possibilities for $u,v>0$. At root coalescences the expressions are analytic by symmetry in the roots. The pair interchange $z\mapsto z/(z-1)$, $w\mapsto w/(w-1)$ negates both radial coordinates and gives the second transformation in (R2) by even spin. Alternatively all the transformations hold on the open Euclidean region and continue as real analytic identities throughout the positive quadrant. For instance when the roots pass through a repeated real root above one the crossed evaluation agrees up to and through coalescence from the conjugate region. This also explains the real-axis prescriptions for $u^s$ and $v^s$.

Write $R=\rho(z)$ and $S=\rho(w)$ as in the notes. With $z,w\in\mathbb C\setminus[1,\infty)$ the direct expansion has the form
\[
                       F(u,v)=u^{-\nu}P(u,v)+Q(u,v).             \tag{R3}
\]
Here the two functions $P,Q$ are single-valued and analytic in the two roots, symmetric, and include the removable points at either root zero. A branch of $u^{-\nu}$ is chosen explicitly when evaluating (R3). Indeed after the leading power is taken out, both exponents in a monomial in $R,S$ are nonnegative integers. Use (R1), the angular exponential expansion of the Legendre polynomial, and the spin and parity rules of the radial expansion. The exponents before removal are $d+$ nonnegative integers with $d=(D-\ell)/2$. Their coefficients in $G$ are nonnegative. The factors $R/z=(1+R)^2/4$ and $S/w=(1+S)^2/4$ are analytic and nonvanishing with modulus at most one. The analytic subtraction $-1-v^{-s}$ is included in $Q$, using the separate logarithms of $1-z$ and $1-w$. For real $v>0$ where those two arguments have positive real parts this is the ordinary real power. The two projections satisfy
\[
        |P|+|Q|\ \le C(1-t)^{-4s},\qquad t=\max(|R|,|S|).
                                                                    \tag{R4}
\]
For $t\ge1/2$ this follows by bounding the positive series at aligned radii $t$, where the correlation is $O((1-t)^{-4s})$ by crossing to small arguments, since $1-Z(t)=(1-t)^2/(1+t)^2$ for $Z(t)=4t/(1+t)^2$. Removing either initial radial power costs at most a constant at these radii. The removed Wick terms obey the same bound, and for smaller $t$ use convergence at $1/2$. For real $v>0$ and $\Re u<1$ the pair interchange gives
\[
       P(u,v)=v^{-h}P(u/v,1/v),\qquad
       Q(u,v)=v^{-s}Q(u/v,1/v).                                \tag{R5}
\]
In fact the roots $a=1-z,\ b=1-w$ obey
\[
             ab=v,\qquad a+b=1+v-u.
\]
They both have positive real part since $b=v/a$ and $\Re(a+b)>0$. The pair interchange takes them to their reciprocals. Thus one can check (R5) either termwise, or by separating the two powers at small positive $u$ and continuing.

We will need a stronger version of (R4) for $v\downarrow0$. Here the projections can have cancellations after combining them. A pointwise estimate on the original correlation on a single branch does not directly give the needed bound on the projections.

## 3. A projection estimate at the opposite OPE

**Proved.** For some constants $C,k$, uniformly on $|u|\le1$, $u\ne1$, and $0<v\le1$,
\[
       |P(u,v)|+|Q(u,v)|
        \ \le\ C |1-u|^{-k}\,(1+|\log v|)^k v^{-\nu}.            \tag{R6}
\]
We will prove the bound on the larger disk $|u+2|<3$, with the distance $3-|u+2|$ in place of $|1-u|^2$. The two roots $a,b$ above have bounded modulus on this disk and moduli at least $c_0 v$ by their product. The real parts of their square roots are at least a fixed positive multiple of $\sqrt v$. Hence $1-|R|,1-|S|\ge c_1\sqrt v$, using $R=(1-\sqrt a)/(1+\sqrt a)$ and the analogous formula for $S$. In particular the projections have the crude bound $C v^{-2s}$ on that disk.

### A stable finite projection

For $N\ge1$, let $\mathcal P_N$ be orthogonal projection on $[0,1]$ with weight $x^4$ onto the span of
\[
         1,x^\nu,x,x^{1+\nu},\ldots,x^{N-1},x^{N-1+\nu}.
\]
Its kernel with respect to $x^4\,dx$ is bounded in absolute value on the square by $C(N+1)^C$. Here and throughout the proof constants can depend on $s$. To check this fact denote the exponents in increasing order by $\lambda_j$, starting at zero. For each $n$ use the function $L_n$ given by the sum of the residues of
\[
      x^t R_n(t),\qquad R_n(t)=\frac1{t-\lambda_n}
             \prod_{j<n}\frac{t+\lambda_j+5}{t-\lambda_j}.
\]
The coefficient of $x^{\lambda_j}$ is the corresponding residue of $R_n$. The integral of $L_n(x)x^{\lambda_j+4}$ is $-R_n(-5-\lambda_j)$ by partial fractions. This is zero for $j<n$ and, multiplied by the leading coefficient for $j=n$, is $1/(2\lambda_n+5)$. This last number is therefore the squared norm.

For a uniform sup bound use $0<x\le1$. The residue at zero is polynomially bounded in $n+1$, by the fixed lower spacing of exponents and multiplying $1+5/\lambda_j$ for $j\ge1$. For the rest integrate on a rectangle with left edge $\Re t=\nu/2$, right edge $\Re t=10(n+1)^2$ and horizontal edges at imaginary parts $\pm10(n+1)^2$. On the left edge each absolute ratio in the product is at most $1+(\nu+5)/|\lambda_j-\nu/2|$, so the product is polynomially bounded by summing logarithms. On the other three edges the factors are $1+O(1/(n+1))$ in modulus and the outside denominator is bounded away from zero. The length is polynomial and $|x^t|\le1$. Continuity covers $x=0$. The bound now follows from the kernel $\sum_{n<2N}(2\lambda_n+5)L_n(x)L_n(y)$.

### Using crossing to extract the projections

Choose a fixed sufficiently small $r>0$ and write $v=rx$ for $0<x\le1$. On a fixed complex disk about $u=1/4$, the **combined** function
\[
       v^\nu F(u,v)= P(v,u)+v^\nu Q(v,u)
\]
is approximated within $C 2^{-N}$ by the span above as a function of $x$. Indeed the crossed projections are analytic and uniformly bounded for $|v|\le 2r$ there by the root description at $v=0$ and compact convergence. Use their Taylor series. The projection error is consequently at most $C(N+1)^C2^{-N}$ by the kernel estimate.

Define $U,V$ by applying $1-\mathcal P_N$ separately to $v^\nu P(u,v)$ and $v^\nu Q(u,v)$ in $x$. For each $x>0$ these are analytic on $|u+2|<3$, and
\[
       |U|+|V|\le C(N+1)^C v^{-2s}.
\]
Indeed the integral terms cost only $C(N+1)^C$, since the crude bound is integrable against $x^4\,dx$ even in square. On the small disk about $1/4$, $u^{-\nu}U+V$ is bounded by the exponentially small projection error.

We give the continuation detail. If a holomorphic function is bounded by $M$ on a disk of radius $4d$ and by $M e^{-bN}$ on the concentric disk of radius $d$, it is bounded by $M e^{-bN/2}$ on the concentric disk of radius $2d$. This is the maximum principle for $\log |f|$ compared with an affine function of $\log |z-z_0|$ on the annulus. Carry the estimate for $u^{-\nu}U+V$ along a circle about zero of radius $1/4$ using a fixed finite chain of such disks of sufficiently small radius and consecutive centers at distance at most $d$. The bound $M=C(N+1)^C v^{-2s}$ works on the whole chain. The two visits at the original disk give linearly independent combinations because $e^{-2\pi i\nu}\ne1$. Thus $U,V$ are separately bounded by $M e^{-c_2 N}$ on a fixed smaller disk, for some $c_2>0$, increasing the constant in $M$ if needed. Carry this estimate for the single-valued $U,V$ to a fixed disk centered at $-2$ by another finite chain inside $|u+2|<3$. Applying the same annulus principle up to radius three gives
\[
          |U|+|V|\le C (N+1)^C v^{-2s}
                          \exp[-c_3 N(3-|u+2|)] .
\]
For the last bound use $\log(3/t)\ge(3-t)/3$ for $0<t\le3$. Take $N$ to be the ceiling of $C'(1+|\log v|)/(3-|u+2|)$ for sufficiently large $C'$. Then $v^\nu(|P|+|Q|)$ is at most polynomial in $N+1$ by the above bound and the integral terms. This proves (R6) because $3-|u+2|\ge |1-u|^2/3$ for $|u|\le1$. The part $r\le v\le1$ follows already from the crude bound.


## 4. Mellin continuation and polynomiality

**Proved.** Put $A+B+C=s$. We claim that the double Mellin transform of $F$ in $\Re A,\Re B,\Re C>\nu$ is
\[
   \int_0^\infty\!\!\int_0^\infty
      u^{A-1}v^{B-1}F(u,v)\,du\,dv
   =m(A,B,C)\prod_{X=A,B,C}\Gamma(X)\Gamma(X-\nu),               \tag{R7}
\]
where $m$ is a real symmetric polynomial on the affine plane. This tube is nonempty because $s/3>\nu$. The following steps include bounds in the entire continued plane of one Mellin variable at a time.

### A partial transform

First fix real $\nu<B<s-2\nu=h-\nu$, the projection of the tube in (R7) onto real $B$, and integrate in $v$ only. For $0<u<1$, (R3), (R5) and (R6) give
\[
       f_B(u)=\int_0^\infty v^{B-1}F(u,v)\,dv
                        =u^{-\nu}p_B(u)+q_B(u).
\]
Here $p_B,q_B$ are the integrals of $P,Q$ respectively. For the tail $v>1$, (R5) bounds $P$ for $v\ge2$ by $O(v^{-h+\nu}(1+\log v)^k)$ from (R6) alone. The choice of $B$ ensures this tail and that of $Q$ are integrable. For $v\in[1,2]$ and $|u|\le1$ use the direct crude bound via the roots, which are uniformly away from zero. At $u=1$ and small $v$ it is the **combined** expression that is needed. It is holomorphic on a fixed complex neighborhood of $u=1$ on its original sheet, with bound $O(v^{-\nu})$, using (R2) in the form
\[
                     v^{-\nu}P(v,u)+Q(v,u).
\]
Both crossed roots stay near zero for $v$ small and $u$ near one. This formula agrees with the direct function on the real region by crossing and continues it. The other parts of the integral for $u$ in this neighborhood are holomorphic by (R5) for large $v$ and compact convergence for intermediate $v$. In particular we do not use separate projection integrability at $u=1$.

Consequently the two functions $p_B,q_B$ on the **open** unit disk are analytic, with
\[
           |p_B(u)|+|q_B(u)|\le C |1-u|^{-k}.                    \tag{R8}
\]
They continue through every point of the circumference but possibly one, $u=1$, by the larger disk in the proof of (R6) and the tail estimate. In applying (R5) a little beyond the circumference one can still use $\Re u<1$ on these arcs. Near $u=1$ the large-$v$ transformation holds by continuation since $\Re(1+v-u)>0$ there. These estimates give absolute integrability of the full transform on the tube by using the small-$u$ estimates and the positive-real inversion in (R2),
\[
                   f_B(u)=u^{B-s} f_B(1/u).
\]
For absolute convergence the same estimates apply to the integral of $|F|$, with the combined estimate near $u=1$. In particular for complex $A,B$ one uses their real parts.

Write $t=\log u$. On $\Re t<0$ use (R8) and $e^{-\nu t}p_B(e^t)+q_B(e^t)$, and on $\Re t>0$ use the inversion just given. These expressions glue analytically throughout $|\Im t|<2\pi$. Indeed they glue near $t=0$ by the holomorphic continuation of the original sheet, and along the rest of the two open imaginary segments by continuation through the arcs in (R8). This argument does not claim gluing across $t=\pm 2\pi i$.

### Global estimate with the poles left in

Denote the left side of (R7) by $T_B(A)$. In its original strip it equals the integral of $e^{At} f_B(e^t)\,dt$ on any horizontal line $\Im t=\theta$, $|\theta|<2\pi$, by the estimates at either end. At the left end use the two convergent power series (R8). Their coefficients are bounded by $C(n+1)^k$ by Cauchy's inequality on $|u|=1-1/(n+2)$. At the right end use inversion. Subtracting finitely many powers on each half-line therefore gives continuation to the whole $A$ plane, with at most simple poles at
\[
                 A,\ C\in\{\nu-n,-n:n=0,1,\ldots\},              \tag{R9}
\]
where the notation means a pole when **either** variable takes one of the displayed values. The left and right pole lists are disjoint. Away from fixed small disks about the poles, one has
\[
         |T_B(A)|\le C(1+|A|)^k e^{-2\pi|\Im A|}.               \tag{R10}
\]

For detail, take $\theta$ with sign of $\Im A$ and modulus $2\pi-(1+|\Im A|)^{-1}$, taking the positive choice if necessary. The cost from $e^{i\theta A}$ is at most $e\,e^{-2\pi|\Im A|}$. Put $N=\lceil 4(1+|A|+s)\rceil$. On the left half-line subtract the terms with $n<N$ from both series. Each subtracted integral contributes that common phase factor times a coefficient times $e^{i(n-a)\theta}/(A+n-a)$, $a=0$ or $\nu$, polynomially bounded apart from the common factor. For $t=-x+i\theta$ on $0\le x\le1/N$, bound the original integrand with (R8), since $|1-e^{-x+i\theta}|\ge c/(1+|\Im A|)$, and bound the finite subtractions directly. The real growth from $e^{-Ax}$ costs at most a constant here. On $x\ge1/N$ the remaining series after multiplication by the real growth is bounded by
$\sum_{n\ge N} C(n+1)^k e^{-nx/2}$. Its integral is polynomially bounded in $N$. On the right use the same argument with $C=s-A-B$ and $-\theta$, giving the very same exponential cost. All powers of the polynomial can be chosen uniformly for real $B$ in a compact subinterval of the chosen strip.

### Dividing out the pole factors

The product of gamma functions in (R7) has no zeros and absorbs precisely the possible poles. For the growth estimate, if $\Re C\ge(s-B)/2$ use
\[
   \Gamma(A)\Gamma(C)=\frac{\pi}{\sin\pi A}
            \frac{\Gamma(C)}{\Gamma(C+1-s+B)} .
\]
The inverse of the gamma ratio has at most polynomial growth. Indeed for a positive shift $a$ choose an integer $n>a$, bound $\Gamma(C+a)/\Gamma(C+n)$ by the beta integral and multiply by $(C)_n$. For the shifted factors use the same argument with $A-\nu,C-\nu$ and the shift $1-s+B+2\nu$, since $\Re(C-\nu)$ stays positive. For the other half-plane exchange $A,C$. This bounds the reciprocal of the entire gamma product in (R7) by $C(1+|A|)^k e^{2\pi|\Im A|}$.

Thus the quotient in (R7) is entire in $A$ and polynomially bounded outside the disks of (R9), hence everywhere by the maximum modulus principle in those disks. It is a polynomial by Cauchy's estimates. The degree bound is uniform for $B$ in a small real interval about $s/3$. By (R2) and change of variables, the original transform is symmetric in $A,B,C$. On a real square about $A=B=s/3$ the quotient is separately polynomial in $A,B$ with uniformly bounded degrees. Interpolating on a finite set of distinct $A$ values in the square shows that it is jointly polynomial there. Holomorphic continuation gives (R7) on the tube, including its symmetry and reality.

On lines of real parts $c=s/3$ the gamma product has exponential decay by the gamma estimates in [TANGENT.md](TANGENT.md) §2. Fourier inversion in $\log u,\log v$ therefore gives
\[
 F(u,v)=\int_{\Re A=\Re B=c} u^{-A}v^{-B}
          m(A,B,C)\prod_{X=A,B,C}\Gamma(X)\Gamma(X-\nu)
          \frac{dA\,dB}{(2\pi i)^2}.                              \tag{R11}
\]
Both integrals in the inversion argument are absolutely integrable with the indicated weights, and $F$ is continuous. For instance insert a Gaussian cutoff in the frequencies and take the limit of convolution with its normalized Gaussian kernel. Formula (R11) continues to the phase region (M4) of TANGENT, by exactly the exponential estimate there.


## 5. A large-energy bound forces the polynomial to be constant

**Proved.** Write $m(A,B,s-A-B)=A^J m_J(B)+\cdots$ with $m_J\ne0$ unless $m=0$. Symmetry under $A\leftrightarrow C$ makes $J$ even. If $J=0$ symmetry makes the polynomial constant. Suppose $J\ge2$.

Use (R11) on a second sheet with
\[
     z=1+i t y,\quad w=1+i y/t,\quad t>0,\quad M=t+t^{-1},
     \quad y\downarrow0,
\]
\[
    \log u=\log(1+i M y-y^2)-2\pi i,\qquad
    \log v=2\log y-i\pi .
\]
The logarithm without a specified shift on the right is principal. This sheet agrees with the direct OPE on the indicated branch. To verify this, first take $z,w$ in the upper half-plane. The unshifted argument of $u$ and the difference of the arguments of $u$ and $v$ both lie in $(0,2\pi)$ by summing $\arg z$, or $\arg(z/(1-z))$, and the analogous arguments for $w$. The argument of $v$ lies in $(-2\pi,0)$. Thus (M4) holds both before and after the $-2\pi i$ shift in $\log u$. Agreement before the shift follows by continuation from $0<z,w<1$. For $w$ fixed in the upper half-plane and $z$ sufficiently small with small positive argument one can make a clockwise turn of $z$ about zero, keeping (M4) throughout. Indeed the contribution of $\arg(1-z)$ stays uniformly small, and $w$ gives the strict margins at both ends of the turn. This proves agreement on an open set after the shift and hence throughout the product of upper half-planes. The direct expansion (R3) is regular on the continuation paths apart from the known power at zero.

On this ray $1-\max(|R|,|S|)\ge c_t\sqrt y$ by the explicit square roots. Bound (R4) therefore gives
\[
                            |F|\le C_t y^{-2s}.                   \tag{R12}
\]
We now calculate a limit from (R11),
\[
 \begin{split}
   \lim_{y\downarrow0} y^J F
      = i e^{i\pi\nu}(-i)^J\int_{\mathbb R}
          &m_J(B)\,\Gamma(B)\Gamma(B-\nu)\\
          &{}\cdot\Gamma(J-2B)\, M^{2B-J}\,db,\qquad B=c+ib .
 \end{split}                                                       \tag{R13}
\]

For the gamma facts used here, at fixed positive real part one has
$|\Gamma(a+ib)|\le C_a (1+|b|)^{a-1/2}e^{-\pi|b|/2}$, with a comparable lower bound. We also need $\Gamma(Z)/\Gamma(Z+d)\sim Z^{-d}$ as $|\Im Z|\to\infty$ at fixed $\Re Z>0$, for a fixed complex $d$ with $\Re d>0$. To see the latter, substitute $x=e^{-v}$ in the beta integral. Subtract the Laplace transform of $v^{d-1}$ from the transform of $(1-e^{-v})^{d-1}$. The difference of their integrands without the oscillation is $O(v^{\Re d})$ near zero, with the $j$th derivative $O(v^{\Re d-j})$, and has integrable derivatives away from zero because of the exponential. Split at $1/|\Im Z|$ and integrate by parts on the right with $j>1+\Re d$. This gives error $O(|\Im Z|^{-1-\Re d})$. Division by $\Gamma(d)$ gives the claimed ratio. Comparison with real part $1/2$, where reflection gives the modulus exactly, proves the preceding two-sided estimate.

Put $A=c+ia$. For fixed $b$ and $a\to-\infty$, reflection and the ratio just proved give
\[
 \Gamma(A)\Gamma(A-\nu)\Gamma(C)\Gamma(C-\nu)
 \ \sim\
     -4\pi^2 e^{-2\pi i A+i\pi\nu}(-A)^{-1-2B}.
\]
Indeed the two sine reciprocals contribute the phases shown, with the gamma ratios having shifts $1-s+B$ and $1-s+B+2\nu$. Put $a=-\lambda/y$ in the negative half. The phase from the two sines cancels the winding of $u^{-A}$. At fixed $\lambda>0$ the remaining $u$ factor tends to $e^{-M\lambda}$. Since
\[
      (-A)^{-1-2B}\sim
       -i e^{-i\pi B}(\lambda/y)^{-1-2B},\qquad
      v^{-B}=y^{-2B}e^{i\pi B},
\]
the $B$ phases cancel as well. The leading polynomial gives $(-i\lambda)^J m_J(B)$ after scaling by $y^J$, and the integration in $\lambda$ yields (R13), including the factor from $da\,db/(2\pi)^2$.

Here is domination for the limit. Write $\alpha=\arg u$ on the specified sheet. The exponential bound in the integrand is
\[
   \exp\{-\pi(|a|+|b|+|a+b|)+\alpha a-\pi b\}
                \ \le\ \exp[-c_t(|b|+y|a|)] .
\]
For $a<0$, separate $b\le0$ and $b>0$ and use $2\pi+\alpha\ge c_t y$. For $a>0$ one can replace $y|a|$ by $|a|$ for all small $y$, by considering $|b|\le 2a$ and $|b|>2a$ separately. The algebraic factor is bounded by
\[
     C y^{-2c}(1+|a|)^{J-1-2c}(1+|b|)^k .
\]
Indeed the gamma pairs in $A,C$ each have power $2c-\nu-1$, their sum $-1-2c$, and the difference between $|a+b|$ and $|a|$ costs at most a polynomial in $|b|$. The positive $a$ half thus vanishes in the scaled limit. In the negative half use $J-1-2c>0$ to bound the scaled integrand with measure by an integrable polynomial times $e^{-c_t(|b|+\lambda)}\,d\lambda\,db$. This justifies taking the limit.

The right side of (R13) cannot vanish for all $M\ge2$. After removing $M^{2c-J}$ it is a nonzero constant times a Fourier transform at $2\log M$ of an exponentially decreasing function of $b$. It is analytic in the frequency in a strip. Vanishing on an interval would imply vanishing everywhere and then zero integrand by Fourier uniqueness, impossible for $m_J\ne0$. But (R12) forces a zero limit for every $M$ since $2s<2\le J$. This contradiction proves that $m$ is constant.

## 6. The constant also vanishes

**Proved.** Suppose $m$ is a nonzero constant. We compute only the first two levels of the $h$ branch and use positivity. Shift $A$ left in (R11) for $u>0$ small, $v$ near one. At $A=\nu-j$ the factor $u^s$ restoring $G$ gives terms
\[
    u^{h+j}\frac{m\Gamma(\nu)}{j!(1-\nu)_j}
       \int v^{-B}\Gamma(B)\Gamma(B-\nu)
          \Gamma(T-B)\Gamma(T-B-\nu)\,\frac{dB}{2\pi i},
       \qquad T=h+j .                                             \tag{R14}
\]
The other poles, $A=-j$, give powers $s+j$ in $G$. We need only a finite contour displacement, for instance to $\Re A=-3/2$. On that line the residual integral including $u^s$ is $O(u^{s+3/2})$ by exponential decay uniformly near one in $v$. The $C$ pole planes stay to the right.

At $v=1$ the integral in (R14) is
\[
        I(T)=\frac{\Gamma(T)\Gamma(T-\nu)^2\Gamma(T-2\nu)}
                       {\Gamma(2T-2\nu)} .
\]
Inserting $(B)_k$ multiplies this by $(T)_k(T-\nu)_k/(2T-2\nu)_k$. For a direct proof, write the two beta integrals pairing $\Gamma(B+k)$ with $\Gamma(T-B)$ and $\Gamma(B-\nu)$ with $\Gamma(T-B-\nu)$. Take their convolution at zero in the coordinate $\log(x/(1-x))$, as in TANGENT §4. The remaining beta integral has parameters $T+k-\nu,T-\nu$. All real parts required on the line through $c$ are positive.

Thus the leading $h$-branch coefficient $L=m\Gamma(\nu)I(h)$ is nonzero. Its sign must be positive since it multiplies $(4r)^1$ in spin zero. With $A_\pm=1\pm 2r\eta+r^2$, use $u=16r^2/A_+^2$ and $v=A_-^2/A_+^2$. The $h$ branch divided by $L(4r)$ has coefficient of $r^2 P_0$ equal to
\[
   -1+\frac{4-48b+32d}{3}
       +16\frac{I(h+1)}{(1-\nu)I(h)}
     =\frac{14\nu^2-4\nu-1}{6(1-\nu)^2},
\]
where $b=h(h-\nu)/(2h-2\nu)$ and $d=(h)_2(h-\nu)_2/(2h-2\nu)_2$. In fact $1-v=8r\eta-32r^2\eta^2+O(r^3)$, and the terms from the $j=0$ integral after normalization are $1+b(1-v)+d(1-v)^2/2+\cdots$ multiplied by $1/A_+$. The spin-zero fraction of $\eta^2$ is $1/3$. This displayed coefficient is **negative** for $0<\nu<1/4$, contradicting even state positivity. Alternatively the scalar descendant contributes $1/3$ there by (2) of the notes, leaving negative primary coefficient $(4\nu^2-1)/(2(1-\nu)^2)$. The other branch cannot contribute to this radial power because $2s$ is noninteger. Hence $m=0$ and (R11) proves the theorem.

## 7. Tests and failed constructions

**Numerical and exact diagnostics.** [search/rigidity.py](search/rigidity.py) checks finite orthogonal projection identities over the rationals, samples the root and gamma estimates, computes both signs at the first two levels of the constant case and tests (R13) by a direct two-dimensional quadrature for the quadratic example below. See [output/rigidity.txt](output/rigidity.txt). None of these samples certifies an infinite bound.

**Numerical exploration.** For $s=21/40$ I tried
$m=A^2+B^2+C^2-1413/20800$ in (R11). The constant cancels the $h$-branch scalar at one. The first $189$ remaining allowed primary coefficients on this branch, through energy $37$, appear positive. On the $s$ branch the correction opposes the Wick contribution with a rapidly growing ratio for the scalars in the test. See [search/crossed_family.py](search/crossed_family.py) and [output/crossed_family.txt](output/crossed_family.txt). The program computes the signs by expanding the Barnes moments above and performing rational radial subtraction. On branch exponent $a=h$ or $s$ it removes the common factor $m_0\,4^{2a}I(a)$ where $m_0=\Gamma(\nu)$ or $\Gamma(-\nu)$ respectively, retaining the polynomial inside the moments. Its Wick loss ratios remove the common positive magnitude $|\Gamma(-\nu)| I(s)$. For the original Wick weight it uses [Henriksson and van Loon](https://arxiv.org/pdf/1801.03512), (2.10), with the angular conversion $C_\ell$ of SPIN. The tested coefficients explain the appeal of this ansatz. The analytic proof excludes it regardless of what those finite signs suggest.

**Numerical failure beyond the theorem.** I also tried damping each gamma pair by $\Gamma(X+1.05)/\Gamma(X+1.80)$, allowing a third series of poles, and retuning the constant to cancel the scalar at one. In this example some sampled low coefficients were already negative. See [search/damped.py](search/damped.py) and [output/damped.txt](output/damped.txt). I have no general exclusion with three or more twist classes here.


## 8. Unrestricted low spins and a moment obstruction

**Proved.** The theorem is unchanged if (R1) is imposed **only above an arbitrary finite spin**. One can even require just that in each bounded twist interval, all sufficiently high spins there obey (R1), with no uniform spin cutoff. These statements include continuous choices of dimensions at the exceptional spins. Here is a more general result giving quantitative content to the obstruction.

Take full identical-scalar crossing with the usual assumptions as in §1, now allowing $1/2<s<1$. Write $d=(D-\ell)/2$, $H=d+\ell$, $C_\ell=4^{-\ell}\binom{2\ell}{\ell}$, $B_H=\Gamma(2H)/\Gamma(H)^2$ and use the positive primary measures $\kappa^2$ in the notes. Take a locally finite set $\Lambda\subset [1/4,\infty)$ with $s\in\Lambda$ and $\Lambda+1\subset\Lambda$. In particular one can take the two sequences in (R1). Suppose some nonidentity primary weight has $d\notin\Lambda$, and let $a$ be the infimum of the support of this **restricted** measure in $d$. We allow $a\in\Lambda$.

**Proved divergence.** Choose any $s<b<1$, any $\epsilon>0$ and any positive integer $m$. Define on $[a,a+b)$
\[
           \psi_m(d)=|d-s|
             \prod_{\substack{g\in\Lambda,\ g\le a+b\\g\ne s}}|d-g|^m .
\]
Then
\[
 \sum_{\substack{d\notin\Lambda\\a\le d<a+b}}
     \kappa^2 C_\ell B_H (1+H)^\epsilon \psi_m(d)=\infty.          \tag{R15}
\]
The sum includes integration as necessary. In particular there have to be unbounded spins already in this finite band of half-twists outside $\Lambda$. On a bounded set of dimensions and spins the primary mass is finite by convergence and positivity of the leading radial term at any interior aligned point.

### Proof with two different tests

Use
\[
       U(x,y)=[x(1-y)]^{-s}G(x,1-y)=U(y,x)
\]
at small positive $x,y$. A polynomial $W$ acts in a variable by replacing its argument by the shift $f(x)\mapsto f(2x)$. Thus on a power $x^q$ its multiplier is $W(2^q)$. Take $W$ with just the following roots.

* There is a root $1$ of multiplicity one.
* There are roots $2^{g-s}$ of multiplicity $m$ for $g=0$ and for all $g\in\Lambda$ with $g\le a+b$, $g\ne s$.

Normalize by $-(\log2)W'(1)=1$ and put $V=W^2$. Thus $W$ sends $\log(1/x)$ to one, while $V$ kills it. Both kill constants. On the interval in question $|W(2^{d-s})|+V(2^{d-s})\le C\psi_m(d)$, by factoring the simple differences. Also $V(2^{d-s})>0$ away from $\Lambda$ in this interval.

Apply $V$ in $x$ and $W$ in $y$ to the equation and then set both variables equal to $t\downarrow0$. We detail the errors. Use the nonnegative power expansion of $G$ in the original arguments as in [LIMIT.md](LIMIT.md) (A3). On the left, powers of $x$ before the leg factor are zero for the identity and $d+n$, $n$ nonnegative integral, for the rest. The sum with power at least $a+b$ at the finitely many shifted points is, after including legs,
\[
                              O(t^{a+b-2s}).
\]
Indeed compare the small first argument to $1/2$ by positivity, and use $G(1/2,1-y)=O(y^{-s})$ by crossing. The same bound applies on the right with $x,y$ interchanged. For smaller powers, the identity and *every* term from $d\in\Lambda$ are annihilated in the small argument. For the others one must have $n=0$ because $b<1$. The coefficient is exactly the leading collinear term (T3) of [TWIST.md](TWIST.md). Dividing out the measure $\kappa^2 C_\ell B_H$, this term on the left is
\[
           x^{d-s} f_H(y),\qquad
           f_H(y)=\frac{(1-y)^{H-s}}{B_H}
                   \sum_{n\ge0}\frac{(H)_n^2}{n!(2H)_n}(1-y)^n . 
\]
All operations at positive arguments use convergent series.

Uniformly for $H\ge1/4$ and $0<y<1/2$, for any $0<\theta<1$ one has
\[
      f_H(y)=\log(1/y)+A_H+
         O_\theta\!\left((y(1+H)^2)^\theta
                 (1+|\log y|+\log(1+H))\right).
\]
Indeed write $c_n=(H)_n^2/(n!(2H)_n)$ as in (T3). The recursion there gives
$0\le 1/n-c_n/B_H\le \min(1/n,2H^2/n^2)$ for $n\ge1$, and $B_H\ge H/2$. Thus $A_H=1/B_H-\sum_{n\ge1}(1/n-c_n/B_H)=O(1+\log(1+H))$. The change in that sum at $y>0$ is bounded using $1-(1-y)^n\le(ny)^\theta$ and splitting at $(1+H)^2$. Finally $(1-y)^{H-s}$ is bounded and differs from one by $O((y(1+H))^\theta)$, which gives the estimate.

If the sum in (R15) were finite, choose $\theta$ so small that $2\theta<\epsilon$. The error estimate can be integrated after the polynomial tests, with the factor $\log(1+H)$ absorbed by the slack in the exponent. In the small argument the multiplier is always bounded by $C\psi_m(d)$. In the other argument $W f_H$ has leading term one while $V f_H$ has leading term zero. The equation therefore implies
\[
   0\le
   \sum_{\substack{d\notin\Lambda\\ a\le d<a+b}}
       \kappa^2 C_\ell B_H \,t^{d-s} V(2^{d-s})
    \ \le\ C\left(t^{a+b-2s}+t^{a-s+\theta}(1+|\log t|)\right).
\]
But for any $0<\eta<\min(\theta,b-s)$ the sum on the left is at least $c_\eta t^{a+\eta-s}$ with $c_\eta>0$, by the definition of $a$ and strict positivity of the multiplier away from $\Lambda$. This is impossible. It proves (R15).

### Implications

**Proved.** If all sufficiently high spins in any bounded twist band obey (R1), use that set for $\Lambda$. The sum in (R15) would then have only bounded dimensions and spins. Thus (R1) holds at all spins, giving the stated extension for $s<3/4$. With a stress term, both that premise and even the finiteness of any of the indicated moments on the first exceptional band are impossible.

More generally, if the half-twists form a locally finite set, take $\Lambda$ to consist of $s$ and all half-twists occurring at unbounded spins, together with all their shifts by nonnegative integers. This set is locally finite. The same argument shows that *every* half-twist belongs to it. In particular, with locally finite half-twists in N1 and nonzero stress, some class besides $1$ and $2s$ modulo two must itself occur at unbounded spins at a fixed twist. Local finiteness of half-twists is stronger than having finitely many primaries below each energy. No local finiteness of the actual spectrum was needed in (R15).

**Numerical diagnostics.** [search/filter_pair.py](search/filter_pair.py) tests the power and logarithm cancellations, the uniform error estimate and the scaled response to a sample noninteger twist, including a case in which the eventual sign has not set in at $t=10^{-8}$. See [output/filter_pair.txt](output/filter_pair.txt).

