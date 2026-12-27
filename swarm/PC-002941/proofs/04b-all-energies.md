# 4B. No interval anywhere on the line

**Proved.** For the law of (1.1)–(1.2), at **each fixed nonzero** point strength or fixed nonzero admissible slab contrast, $\gamma(E)>0$ for Lebesgue-a.e. $E>0$. This goes beyond the low-frequency and weak-scattering ranges of Section 4. The proof uses the reflectionless conclusion (3.9) with two kinds of elements of the support. No argument from independent successive transfer matrices is involved.

## B1. Periodic backgrounds

Set all half-separations equal to $s\in(a,2a)$. Then $c=0$. Use physical coordinates $(u,u')$, write $P(l)$ for host propagation over length $l$, and let $U$ be the single inclusion transfer (point jump or slab). Set
$$
 l=(1-b)/2-s,\quad g=2s-b,\qquad
 M=P(l)U P(g)U P(l)=
 \begin{pmatrix}D&B\\ C&D\end{pmatrix}.
 \tag{B1}
$$
The equal diagonals follow by reversal symmetry. These letters are local to this file. All entries are entire functions of energy at fixed physical parameters. We choose an irrational $s$ for which
$$
 \mathcal H=B\,\partial_s C-C\,\partial_s B,\qquad
 \mathcal B=E B+C
 \tag{B2}
$$
are both nonzero as entire functions.

To justify the choice, fix any positive $E=k^2$ for which $U$ has nonzero reflection, equivalently $E U_{12}+U_{21}\ne0$. For points this quantity is $W$ and for slabs it is $-\lambda E\sin(\sqrt{1+\lambda}\,kb)/(\sqrt{1+\lambda}\,k)$. In the traveling basis with columns $(1,\pm ik)^T$ write the first row of $U$ as $(\alpha,\beta)$, so $\beta\ne0$ is purely imaginary and the other row is $(\bar\beta,\bar\alpha)$. The first row of $M$ is
$$
 \left(\alpha^2 e^{ik(1-2b)}+|\beta|^2e^{ik(1-4s)},\
        2\beta\operatorname{Re}(\alpha e^{ikg})\right).
$$
The imaginary part of the first entry is $(kB-C/k)/2$ and the second entry is $-i(kB+C/k)/2$. One has a nonzero harmonic in $s$ of frequency $4k$, the other one of $2k$. They cannot be proportional on an interval. Thus the two functions in (B2) are nontrivial real analytic functions of $s$ at this fixed $E$. Avoid their isolated zeros and choose an irrational $s$.

On a passband $|D|<1$ put $\mu=\sqrt{-C/B}>0$ and $e^{i\theta}=D+i\mu B$. Columns $v_\pm=(1,\pm i\mu)^T$ diagonalize $M$, with multipliers $e^{\pm i\theta}$. The continuous lift of $\theta$ increases strictly. In fact applying the derivative bracket identity of Section 3 to the solution with initial value $v_+$ and its conjugate gives
$$
                 2\mu\,\theta'=\int_0^1 w |u|^2\,dx>0.
 \tag{B3}
$$
Thus $e^{i\theta}$ continues as the decaying multiplier for small positive imaginary part of energy. Each component of $|D|<1$ on the whole real axis is bounded, since twisted problems at periodic and antiperiodic phase are bounded below with unbounded sequences of eigenvalues and $|D|<1$ itself admits a unitary twist. The endpoints have $D=\pm1$. By (B3) the angle traverses a full interval between consecutive multiples of $\pi$. Use the folded frequency $t=2\theta\bmod 2\pi$ in $[-\pi,\pi]$, ignoring fold points.

On the open gaps $|D|>1$ the two limiting half-line directions have distinct real projective limits, being the two eigenlines. They violate (3.9), which requires them to be conjugate. Apart from the discrete set of edges, $Z$ is therefore contained up to a null set in the union of the passbands.

## B2. A localized perturbation in the support

Increase $A_0$ by a real $\delta$ near zero, keeping other labels $s$. This still lies in the support. Unlike an isolated motion of one point it respects the exact gap. By (1.2) the changed centers are $O_M(|\delta|(1+|j|)^{-M})$ for all $M$. Differentiating at the constant labels gives
$$
 \sum_j c'_j e^{-ijt}=
  i\frac{\chi(t)\sin(ts)}{1-\chi(t)+\chi(t)\cos(ts)}
  =i f_s(t),\qquad c'_j=\left.\partial_\delta c_j\right|_0.
 \tag{B4}
$$
Indeed the derivatives of the series in (1.6) after removing its linear term are $\cos(ts)-1$ and $-i\sin(ts)$. The denominator in (B4) stays positive. Differentiability in $\ell^1$ along this change follows from coordinate differentiability and the summable sensitivity majorant.

On a compact subinterval of a passband the defect is an $\ell^1$ change of transfers of norm $O(|\delta|)$ uniformly, including in a small closed upper half-neighborhood. The following are details connecting scattering and the boundary test (3.9). In the analytically continued Bloch basis write the new recursion as $Y_{j+1}=(D_0+V_j)Y_j$, with $D_0=\operatorname{diag}(\zeta,\zeta^{-1})$, $\zeta=e^{i\theta}$ of modulus at most one. The right solution $Y_j=\zeta^j U_j$ asymptotic to the first mode is obtained from
$$
 U_j=e_1-\sum_{l\ge j}(D_0/\zeta)^{j-1-l} V_l U_l/\zeta .
$$
All the diagonal powers have norm one. For small $|\delta|$ this is a contraction on bounded sequences, with the solutions continuous up to the real interval by uniform summable tails at each fixed index and iteration. For the left solution use $Y_j=\zeta^{-j} U_j$, free vector $e_2$ and the forward sum $\sum_{l<j}(\zeta D_0)^{j-1-l}\zeta V_l U_l$ with positive sign. In the open half-plane these are the decaying rays by (3.4). At real energies the conjugate of the left solution is asymptotic to the first mode at the left. Equality (3.9) says that this conjugate and the right solution give the same line.

In real-energy interaction coordinates $D_0^{-j}Y_j$ the transfer from $-\infty$ to $+\infty$ is the ordered product of $1+D_0^{-j-1}V_jD_0^j$. It converges absolutely in the sense of summable deviations and is differentiable at $\delta=0$ in view of the $\ell^1$ estimate. Conjugate symmetry gives conjugate off-diagonal entries. The preceding line equality forces both to vanish. Apply (3.9) to a **countable** sequence of nonzero $\delta$ tending to zero and cover the passband by compact intervals. It follows that the upper off-diagonal derivative must vanish a.e. on $Z$ there.

Let $A=\left(\begin{smallmatrix}0&1\\-E&0\end{smallmatrix}\right)$ generate the host transfer. A change of the cell center differentiates (B1) to $MA-AM=\operatorname{diag}(-\mathcal B,\mathcal B)$. A change of $s$ gives upper off-diagonal in the Bloch basis $-i(\mu B_s+C_s/\mu)/2$. The latter term occurs at cell zero, the former with weights $c'_j$. Multiplying by the interaction phases and dropping the common nonzero factor $-ie^{-i\theta}$, the necessary equality is
$$
             \frac{\mu B_s+C_s/\mu}{2}+\mathcal B f_s(t)=0 .
 \tag{B5}
$$

## B3. Nonidentity on every analytic subinterval

The first term in (B5) is $\mathcal H/(2\mu B)$. On $3<|t|<\pi$ the second term is zero, so (B2) rules out an identity. On each transition $1<|t|<3$ the expression is real analytic. An identity there would force the first term to vanish to every order at the endpoint $|t|=3$ because $\chi$ is flat there. This point is interior to the passband by (B3). Analyticity of the first term again contradicts (B2).

In the core $0<|t|<1$, $f_s(t)=\tan(st)$. We use the following elementary fact about this periodic cell.

**Claim.** $D(E)-1$ and $D(E)+1$ each have a simple zero.

For the bottom periodic eigenvalue, minimize the real Rayleigh quotient. A minimizer can be taken nonnegative by taking its absolute value. It is strictly positive by the differential equation and uniqueness, also at a point interaction since the derivative jump would then be zero at a zero. A second independent real minimizer would give a linear combination vanishing somewhere, contradicting the same argument after taking absolute values. For the first antiperiodic eigenvalue we check $M\ne-I$. Cayley–Hamilton for $U P(g)$ gives
$$
 M=\operatorname{tr}(U P(g))P(l)U P(l)-P(1-4s).
 \tag{B6}
$$
The functional $T\mapsto E T_{12}+T_{21}$ annihilates host propagations and is invariant under $T\mapsto P(l)T P(l)$ by multiplication. If it is nonzero on $U$, then $M=-I$ would force $P(1-4s)=I$. This is impossible for $E\le0$ since the length is positive. For points and positive first antiperiodic energy, a Dirichlet sine trial function on the longer host gap across the cell boundary, extended with the antiperiodic sign and zero elsewhere, gives $k\le\pi/(1-2s)$. Thus $0<k(1-4s)<2\pi$. For slabs the first antiperiodic energy is positive, and the trial $e^{i\pi x}$ gives $k\le\pi/\sqrt{1-2b}$, also excluding $P(1-4s)=I$. The remaining case for slabs is $U=\pm I$ at a resonance. It would require $P(1-2b)=-I$, whereas $k(1-2b)<\pi$. So this eigenvalue is also simple. The determinant argument of Section 3.3 applies verbatim with twist $1$ or $-1$, giving simple zeros of $2\mp2D$ at these simple eigenvalues. This proves the claim.

Suppose now that (B5) held identically on an open part of the core. In that germ
$$
 \tan\big(s(2\theta-2\pi j)\big)=-\mathcal H/(2\mu B\mathcal B)
 \tag{B7}
$$
for a fixed integer $j$. Continue $\theta$ by $\cos\theta=D$ around a simple zero of $D-1$ and around a simple zero of $D+1$, returning to the base neighborhood after each loop. Paths to small circles and back can avoid the discrete set $D^2=1$ and zeros of $B\mathcal B$. The identities are meromorphic along the paths, so poles of the tangent do not obstruct the identity. Each circuit acts by reflection $\theta\mapsto 2\pi m-\theta$ by the local square-root expansion, with $m$ even for the first and odd for the second. Thus the composite returns with a change of $2\pi$ times a nonzero odd integer $h$. The sign of the change is immaterial. The right side of (B7) returns to itself because $\mu=\sin\theta/B$. The left side would have to be unchanged after adding $4\pi h s$ to the tangent argument. Irrationality of $s$ rules this out. This continuation concerns the analytic germ of the tangent in (B7), so it requires no analytic continuation of the cutoff.

Hence (B5) holds only on a null set, since a nontrivial real analytic function on an interval has isolated zeros and all omitted edges and subdivision points form a countable set. Together with (3.9) this proves the stated a.e. result. It allows isolated exact transmissions, for example a slab transfer $\pm I$ at a single-slab resonance. A positive Lyapunov exponent is an exponential transmission statement and by itself does not identify the spectral type as pure point.

**Numerical.** [The finite defect test](../data/check_1d.txt) compares (B4) and (B5) to central differences of the relative transfer derivative, and checks both simple edges for sample parameters.
