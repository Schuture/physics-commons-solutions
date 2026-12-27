# A crossing-symmetric stress perturbation with the low Wick data held fixed

## 1. What is proved

**Proved.** Fix $1/2<s<3/4$ (in particular any $s$ in N1). Use the identical-scalar equations, conventions, Wick tower and common analytic domain $\Omega^2$ of [NOTES.md](NOTES.md) §8. Write $G_{D,\ell}$ for an individual block in normalization (1), including $(4r)^D$ and without its squared OPE coefficient. For **any** fixed finite cutoff $D_*$ there is an exactly crossing-symmetric first variation
\[
 {\cal H}=G_{3,2}
  +\sum_{\substack{D=2s+2n+\ell>D_*\\ n\ge0,\ \ell\ge0\ \mathrm{even}}}
       4^{-D}\left(a_{n\ell}G_{D,\ell}
                      +b_{n\ell}\partial_D G_{D,\ell}\right),               \tag{M1}
\]
normal on compact subsets with all fixed derivatives. Here $a,b$ are real and bounded in absolute value by $C(1+D)^C$. There is no identity variation. The complete stress family appears once. One can always take $D_*>3$ by raising the cutoff first.

**Proved consequence for positive data.** Put $p=\kappa_T^2$. For each sufficiently small $p>0$ there are positive unitary single-correlator block data with unit identity, exactly this stress weight, and the Wick data fixed up to $D_*$ apart from this insertion. In particular the only coupled relevant scalar can stay at $2s$ with squared coupling two. One can achieve all of the following at once.

* On **every** fixed compact $K\subset\Omega^2$ the crossing residual is $O_K(p^2)$, including any fixed derivatives. A single family of data as $p\downarrow0$ works for all these compact sets.
* An arbitrary fixed finite list of continuous linear crossing tests in the compact-open topology can be met **exactly** for all sufficiently small $p$.
* Only $O(|\log p|^3)$ Wick primary weights and dimensions change. Relative changes in weights and absolute dimension changes can all be made smaller than $\sqrt p$.

These are statements about crossing of one four-point function. The construction varies all needed even spins and, unlike [POWER.md](POWER.md), can use changes in dimensions even on real kinematics. The full-block derivative in (M1) is intrinsic to a first variation. The positive data in the consequence use only ordinary blocks. Neither (M1) nor the estimate $O_K(p^2)$ asserts the existence of an exact positive solution at fixed $p$.

**Proved functional obstruction.** In addition to the finite-test obstruction, consider any linear functional on the crossing differences which exchanges with both the Wick sum and (M1), and whose block response is differentiable with derivative the response to the derivative block at the indicated Wick dimensions. Suppose its identity response and all admissible block responses at the Wick point are nonnegative. Then it **vanishes on the stress response**. Indeed the Wick identity forces all the original responses, including the identity, to vanish. All the affected dimensions are internal points of allowed intervals, so their response derivatives vanish as well. Apply the functional to crossing for (M1). This gives the claim under the stated exchange conditions, which matter for singular boundary functionals. The argument tolerates other fixed low data of the Wick solution and a constraint only allowing its single relevant scalar. It does not cover an extra isolation of spin two inconsistent with the Wick spectrum or disallowing local dimension shifts on the affected tail.

The Mellin construction below is motivated by exchange diagrams and their contact freedom. Compare R. Gopakumar and A. Sinha, [On the Polyakov-Mellin Bootstrap](https://arxiv.org/pdf/1809.10975), (2.1), (2.8), (2.11). I give the residue, convergence and inversion proofs, so no assertion about existence of a bulk theory or of its perturbation series is needed.

## 2. A symmetric integral

**Proved construction.** Write $u=zw,\ v=(1-z)(1-w)$, $\nu=s-1/2$ and $T_j=j+1/2$. Use three Mellin variables $A+B+C=s$. Set
\[
 \begin{split}
 h_j&=\frac{128}{3\pi^2\,j!(5/2)_j},\qquad
 E(A)=\sum_{j=0}^\infty \frac{h_j}{\Gamma(\nu-j)^2(A-\nu+j)},\\
 M(A,B,C)&=P(A,B,C)+\sum_{\rm cyclic}
         \left((B-C)^2+\tfrac12(B+C)(1-B-C)\right)E(A).
 \end{split}                                                       \tag{M2}
\]
Here $P$ is a real symmetric polynomial to be chosen. The residues are $O_s((j+1)^{-3/2-2\nu})$ by the gamma recursion, since
$\Gamma(\nu-j)^{-2}=(1-\nu)_j^2/\Gamma(\nu)^2$. For the power bound, products $(a)_j/(b)_j$ with fixed positive $a,b$ are comparable to $(j+1)^{a-b}$ by summing logarithms with $O((j+1)^{-2})$ errors. In particular $M$ is polynomially bounded away from fixed neighborhoods of its pole planes. Define, initially on real positive $u,v$,
\[
 {\cal H}(u,v)=u^s\int
 u^{-A}v^{-B} \Gamma(A)^2\Gamma(B)^2\Gamma(C)^2 M(A,B,C)
                     \frac{dA\,dB}{(2\pi i)^2},                    \tag{M3}
\]
on upward lines with all real parts $c=s/3$. The restriction $s<3/4$ gives $c>\nu$. The integral is real by conjugation. By permuting the variables,
\[
 {\cal H}(u,v)=(u/v)^s{\cal H}(v,u),\qquad
 {\cal H}(u,v)={\cal H}(u/v,1/v).
\]
There is absolute convergence for complex arguments with phases $\alpha=\arg u,\ \beta=\arg v$ satisfying
\[
        \max(|\alpha|,|\beta|,|\alpha-\beta|)<2\pi .                \tag{M4}
\]
If the distance from equality is $\delta$, the bound is polynomial in $\delta^{-1}$ and in the moduli of the arguments and their inverses. Indeed the three squared gamma factors give a polynomial times $\exp(-\pi(|a|+|b|+|a+b|))$, with $a,b$ the imaginary parts of $A,B$. The phase multiplier is $\exp(\alpha a+\beta b)$, leaving at least $\delta(|a|+|b|)/2$ exponential decay by separating according to the signs of $a,b,a+b$. For the gamma estimate at fixed positive real part one can rotate its defining integral toward argument $\pm(\pi/2-1/(1+|a|))$, choosing the sign of $a$. This gives the required bound directly. The gamma recursion extends such estimates to fixed finite intervals of real parts away from poles.

## 3. The shifted contour and its terms

**Proved.** For small $u$ and $v$ near one shift $A$ to the left. There are two kinds of terms in $\mathcal H$.

1. At $A=\nu-j$ the simple pole gives
\[
 S=\sum_{j\ge0} h_j u^{T_j}
  \int v^{-B}\Gamma(B)^2\Gamma(T_j-B)^2
       \left((2B-T_j)^2+\tfrac12 T_j(1-T_j)\right)
                   \frac{dB}{2\pi i}.                             \tag{M5}
\]
2. At $A=-n,\ n\ge0$ the double pole gives
\[
 u^{s+n}\left\{
    L_n(v) - K_n(v)\log u\right\},\qquad
 \begin{cases}
 K_n=K(-n,v)/(n!)^2,\\
 L_n=(\partial_A K(-n,v)+c_n K(-n,v))/(n!)^2,
 \end{cases}
\]
where $c_n$ is the logarithmic derivative at $-n$ of $((A+n)\Gamma(A))^2$, and
\[
 K(A,v)=\int v^{-B}\Gamma(B)^2\Gamma(s-A-B)^2 M(A,B,s-A-B)
                                      \frac{dB}{2\pi i}.           \tag{M6}
\]
In particular $c_n=2(\Gamma'(1)+\sum_{i=1}^n1/i)$ by the gamma recursion. Neither the second set of poles nor the translated integrals require residues in $B$ or $C$.

Here are estimates giving convergence and the extension we will use. In the region $|\alpha|\le3\pi/2,\ |\beta|$ sufficiently small, these series after removing the leading powers and separating the logarithm have a polynomial bound in $1/(1-Q)$, $|v|^{\pm1}$ and $|u|^{\pm1}$ whenever
\[
       Q=\frac{|u|}{(1+\sqrt{|v|})^2}\exp(10|\beta|)<1.            \tag{M7}
\]
The assertion for the separated power series is understood on the indicated branches, with coefficients also analytic at $u=0$ after the leading powers are removed.

To see this, for fixed $B$ with real part $c$ shift $A$ to $-X$, $X=N+1/2$. The poles of $C$ stay to the right, and the horizontal parts vanish by the gamma bound above. At each finite shift all integrations are absolutely convergent. On the new line and on small circles about the poles passed, write $T_0=s-\Re A$, and put $\Re B=b_0$, $\Re C=T_0-b_0$ where
\[
 b_0=\frac{T_0\sqrt{|v|}}{1+\sqrt{|v|}}
            \quad\text{clipped to }[c,T_0-c].
\]
One can use circles of fixed sufficiently small radius depending on $s$, so $T_0>2c$ even at the first pole, and all other pole planes are avoided. These $B$ contour translations cross no poles and follow by the same decay estimates. Write $A=-X+ia$ with $X$ now allowed to vary also on the circles. By reflection and the beta integral,
\[
 |\Gamma(A)\Gamma(B)\Gamma(C)|
 \le C_s e^{-\pi|a|}
   \mathrm B(b_0,T_0-b_0)
   \left|\frac{\Gamma(s-A)}{\Gamma(1-A)}\right|.
\]
Indeed $|\sin\pi A|^{-1}\le C_s e^{-\pi|a|}$ there. The last ratio is bounded by $\mathrm B(T_0,1-s)/\Gamma(1-s)$, uniformly bounded. Integrating over $|b|\le10T_0$ with the phases included gives, up to a polynomial in $1+T_0$, at most
\[
 |u|^X |v|^{-b_0} \mathrm B(b_0,T_0-b_0)^2 \exp(10T_0|\beta|).
\]
On $|b|>10T_0$ one also has the bound
\[
 |\Gamma(B)\Gamma(C)|\le
 2^{T_0/2}\Gamma(b_0)\Gamma(T_0-b_0)
            \exp[-\pi(|b|+|b+a|)/4]
\]
by rotating the gamma integrals by $\pi/4$. Here $\Gamma(T_0)/|\Gamma(T_0-ia)|\le\exp(\pi|a|/2)$ for $T_0\ge1/2$, directly from the Euler product by comparison to the ratio at $1/2$ and reflection. For $T_0$ slightly smaller than $1/2$ on a first circle one can shift it up by one at a polynomial cost. Thus in the previous **squared** estimate we can gain an extra factor bounded by
\[
   C(1+|a|)^C 2^{T_0}
    \exp\left[-\tfrac\pi2 (|b|+|b+a|-2|a|)\right].
\]
Use this improvement when $|b|>10T_0$ and $|b|\ge 4|a|$. Else in this tail $|b|<4|a|$, so the original $a$ decay suffices. This gives the same integrated bound, for instance for $|\beta|\le 1/100$. On the circles one uses the resulting $B$ integral estimate and integrates over the bounded circle, also with $u^{-A}$ omitted for estimating the separated Laurent coefficients.

For the beta factor, up to a polynomial in $1+T_0, |v|^{\pm1}$,
\[
 |v|^{-b_0}\mathrm B(b_0,T_0-b_0)^2
                 \le C(1+\sqrt{|v|})^{-2T_0}.
\]
Indeed the beta integral is bounded by a polynomial times
$(b_0/T_0)^{b_0}(1-b_0/T_0)^{T_0-b_0}$. Split off the integrable density $t^{c-1}(1-t)^{c-1}$ and maximize the rest, which replaces both exponents by exponents smaller by $c$, at most a polynomial loss since both original exponents are $\ge c$. Substitution gives the bound without clipping. In the lower clipping case $T_0\sqrt{|v|}\le 2c$ and the beta function is bounded, which proves it with an extra $|v|^{-c}$ cost. Upper clipping is the same with $v$ inverted and an overall $|v|^{-T_0}$.

These estimates give a polynomial times $Q^N$ for the shifted contour and the analogous power bounds for the individual residues. In estimates for a Laurent coefficient at the $n$th pole, compare $T_0$ on its circle with the value at the center, whose difference is bounded, at only polynomial cost in $|v|^{\pm1}$ and $1+n$. This proves the series claims by summing and letting $N$ increase. The arguments only use elementary gamma and beta identities. For instance the reflection formula follows by integrating $x^{z-1}/(1+x)$ around the positive-axis cut for $0<\Re z<1$ and using recursion. The modulus comparison from the Euler product also follows by applying $\mathrm B(z,n+1)=n!/\prod_{i=0}^n(z+i)$ and taking the gamma integral limit after scaling.



## 4. Identifying the stress contribution

**Proved.** For equal dimensions the quadratic operator with eigenvalue $[D(D-3)+\ell(\ell+1)]/2$ acts on $u^T v^{-B}$ by multiplying it by
\[
  2T^2-3T-C^2-B^2+v C^2+B^2/v-u(C^2+B^2/v),\qquad C=T-B .
\]
Indeed use the operator before doubling in §3 of the notes, $z^2((1-z)\partial_z^2-\partial_z)$ plus its $w$ counterpart and
$zw((1-z)\partial_z-(1-w)\partial_w)/(z-w)$. Write
\[
       R_j(B,C)= h_j((B-C)^2+T_j(1-T_j)/2),\qquad T=B+C=T_j.
\]
Applying the operator minus three to (M5) gives zero because
\[
 \begin{split}
 &(2T^2-3T-3)R_j
   + B^2\big(R_j(B+1,C-1)-R_j\big)
   + C^2\big(R_j(B-1,C+1)-R_j\big)\\
 &\hspace{22mm}= R_{j-1}(B,C-1)+R_{j-1}(B-1,C).                 \tag{M8}
 \end{split}
\]
Use zero on the right for $j=0$. The shifts follow by $\Gamma(x+1)=x\Gamma(x)$ and translating the $B$ contour. The factors cancel any poles crossed. For instance $v C^2$ shifts the contour left by one with $B^2\Gamma(B)^2$ now regular at zero. For the term with the preceding $j-1$ the initial contour has $0<c<T-1$. Identity (M8) follows by expansion in $B-C$ and $h_{j-1}=j(j+3/2)h_j$. Differentiation is justified near $v=1$ by §3.

For normalization, with $0<\Re B<T$,
\[
 \int\Gamma(B)^2\Gamma(T-B)^2(B)_k\frac{dB}{2\pi i}
   =\frac{\Gamma(T)^4}{\Gamma(2T)}\frac{(T)_k^2}{(2T)_k}.
\]
This follows by multiplying the Fourier transforms of $e^{(b_0+k)t}(1+e^t)^{-T-k}$ and $e^{b_0t}(1+e^t)^{-T}$, taking the convolution at zero and evaluating beta integrals. The transforms are integrable by the gamma estimates, or one can insert Gaussian damping and take the elementary approximate-identity limit. Expand $v^{-B}$ in $1-v$. At $j=0$ the first two coefficients vanish. The quadratic coefficient including $h_0$ is $3/8$. At $j=1$ the constant is $-1/2$. For example for $j=0$ the moment of $(B)_2 R_0/2$ divided by $h_0\Gamma(T)^4/\Gamma(2T)$ is $9/1024$. Thus (M5) starts with
\[
           \sqrt u\,\big(\tfrac38(1-v)^2-\tfrac12 u\big)
                    +O(r^4)=(4r)^3 P_2(\eta)+O(r^4).
\]
Every order in $r$ has polynomial angular coefficients. Under $r\mapsto-r$ the variables $(u,v)$ go to $(u/v,1/v)$, and $\sqrt u=4r/A_+$ acquires a minus sign in addition to division by $\sqrt v=A_-/A_+$. Interchanging $B,C$ makes (M5) odd as a series in $r$. Therefore (M8), the leading term and the nonsingular even-level recurrence in the notes identify (M5) with the physical stress block. We can continue this **block** in $|r|<1$ for real angles using §8 of the notes. It has at most polynomial growth in $(1-|r|)^{-1}$ there. This step does not continue the residue sum term by term outside its proven range.

## 5. Eliminating any finite initial segment of the Wick tower

**Proved.** Choose an integer $m\ge0$ with $2s+2m\ge D_*$. In (M6) let $v=e^x$. On $\Re B=(s-A)/2$ for real $A$ near $-n$, write $B=(s-A)/2+i t,\ C=(s-A)/2-i t$. Then
\[
 e^{(s-A)x/2}K(A,e^x)=\int_{\mathbb R}e^{-i t x}
  |\Gamma((s-A)/2+i t)|^4 M(A,B,C)\,\frac{dt}{2\pi}.
\]
The density is even and real. In $A$ the original formula is analytic locally, and differentiating this real-parameter formula is valid by the same bounds (or by moving the contour analytically before differentiating). For each $n=0,\ldots,m$ arrange that the moments of orders $0,2,\ldots,2(m-n)$ of both the density and its $A$ derivative vanish at $A=-n$. This gives
\[
           K_n(v),\ L_n(v)=O((1-v)^{2(m-n)+2}).                 \tag{M9}
\]

Here is a direct interpolation with symmetric polynomials. Let
\[
 \sigma_j=(A+j)(B+j)(C+j),\quad
 W_n=\prod_{0\le j\le m,\ j\ne n}\sigma_j^2,\quad
 X_n=\tfrac12\left(n^2+(s+n)^2/2-A^2-B^2-C^2\right).
\]
Add to $P$ a sum of terms $W_n(p_n(X_n)+\sigma_n q_n(X_n))$, where $p_n,q_n$ have degree at most $m-n$. At each other line $A=-j$ this term and its derivative vanish. At $A=-n$ we have $X_n=t^2$, $W_n>0$ and the $A$ derivative of $\sigma_n$ is $|B+n|^2>0$. Solve first for $p_n$ using the moments of the density and then for $q_n$ using its derivative. Both matrices are Gram matrices of $1,t^2,\ldots,t^{2(m-n)}$ for strictly positive densities with all moments, hence invertible. This proves (M9) and fixes the polynomial in (M2) by convergent integrals. The simple stress poles are unaffected.

## 6. Bounds up to the full open radial disk

**Proved.** For a real angle $\eta=\cos\theta$ continue the radius with
\[
      A_\pm=1\pm2r\eta+r^2,\qquad u=16r^2/A_+^2,\quad v=A_-^2/A_+^2 .
\]
The letters $A_\pm$ denote kinematic quantities, independent of the Mellin variables. By §3 near positive $r=0$,
\[
 {\cal H}=G_{3,2}(r,\eta)
             +r^{2s}\left(F_0(r,\eta)+F_1(r,\eta)\log(4r)\right).             \tag{M10}
\]
Both $F_i$ are analytic at zero, with even powers only. Indeed in each second residue use the even density of §5, $\log u=2\log(4r)-2\log A_+$, and $A_\pm(-r)=A_\mp(r)$. Equivalently use (M3) under $B\leftrightarrow C$ on the full integrand before taking the second residues. Each residue in $A$ is unchanged under exchange $(u,v)\mapsto(u/v,1/v)$ with positive-real logarithms. After extracting $r^{2s}$ and the common $\log(4r)$ this means the two analytic coefficients are even. At radial power $k$ the angular degree is at most $k$, by expanding $A_\pm$. Terms through degree $2m$ vanish by (M9).

It is important to justify a subexponential bound in radial degree. Absolute convergence of a small-$r$ series alone would be inadequate. We show that $F_i$ are analytic for the full disk $|r|<1$ and
\[
     \sup_{|r|=t,\ -1\le\eta\le1}|F_i|\le C (1-t)^{-C},\qquad 1/2<t<1 .    \tag{M11}
\]
Write $r=t e^{i\phi}$, $0<\phi<\pi$, and set $\alpha=2(\phi-\arg A_+)$ and
$\beta=2\arg A_--2\arg A_+$ with arguments continued from $\phi=0$. Both $\alpha$ and $\alpha-\beta$ increase from zero to $2\pi$. For example, using
$A_+=(1+r e^{i\theta})(1+r e^{-i\theta})$,
\[
      \partial_\phi\alpha=(1-t^2)
        \left(|1+r e^{i\theta}|^{-2}+|1+r e^{-i\theta}|^{-2}\right)
              \ge (1-t)/2 .
\]
The same holds with minus signs for $\alpha-\beta$. In particular (M4) holds **both** for $(\alpha,\beta)$ and $(\alpha-2\pi,\beta)$, with a margin at least $(1-t)\min(\phi,\pi-\phi)/2$. Use the two analytic integrals (M3) for these branches, denoted by $H_+,H_-$. In the upper half-disk solve the two linear equations
\[
 \begin{aligned}
 H_+&=G_{3,2}+r^{2s}\big(F_0+F_1\log(4r)\big),\\
 H_-&=-G_{3,2}+e^{-2\pi i s}r^{2s}
                  \big(F_0+F_1(\log(4r)-\pi i)\big).
 \end{aligned}                                                    \tag{M12}
\]
Here $\arg r=\phi$ throughout on the right. For small radii near $\phi=\pi/2$ both equations follow by the shifted contour, since changing $\log u$ by $-2\pi i$ gives sign minus in (M5), and the displayed changes in every double-pole residue. The system is invertible. It therefore continues the two analytic coefficients to the whole upper half-disk. Conjugation gives the lower half-disk. In either half and for $\min(|\phi|,\pi-|\phi|)\ge c_1(1-t)^4$, (M11) follows from §2, since $|1\pm r e^{i\theta}|$ lies between $1-t$ and two.

Near the positive real axis use instead the separated residue series. For $|\phi|\le c_1(1-t)^4$, $|\alpha|,|\beta|\le C|\phi|/(1-t)$, and
\[
 \frac{|u|}{(1+\sqrt{|v|})^2}
       =\frac{16t^2}{(|A_+|+|A_-|)^2}
       \le\frac{4t^2}{|1+r^2|^2}.
\]
At $\phi=0$ the right side is $1-(1-t^2)^2/(1+t^2)^2$. Since
$|1+r^2|^2=(1+t^2)^2-4t^2\sin^2\phi$, choosing $c_1>0$ sufficiently small gives $Q\le1-c_2(1-t)^2$ in (M7) for some $c_2>0$. Thus (M11) holds here as well, with the logarithms of $A_\pm$ at most a further polynomial cost. The residue series is analytic across the positive ray and agrees in the overlapping sectors by continuation from zero. Evenness near zero identifies the upper-half continuation at $r$ with the lower-half continuation at $-r$ by analyticity. This handles the negative ray by reflection. All constants are uniform in the real angle.

Consequently the coefficient at order $k$ in either analytic factor is bounded polynomially in $k$ on $[-1,1]$, by Cauchy's inequality at $t=1-1/(k+2)$. Its Legendre coefficients satisfy the same kind of polynomial bound by orthogonality.



## 7. Inverting the full radial series

**Proved.** The next issue is to expand the two series in actual conformal families. Positivity of radial powers alone does not solve this problem. Here is a polynomial bound on the triangular block transform and its inverse. All levels in this section are even. In intermediate matrices use the orthonormal Legendre basis $\widehat P_j=\sqrt{(2j+1)/2}\,P_j$. Changing back to standard Legendre incurs only polynomial factors.

Consider the matrix taking coefficients of normalized blocks $4^{-D}G_{D,\ell}$ to coefficients of powers $r^{2s+M}$ in this basis, using a unit coefficient of $\widehat P_\ell$ at the initial power. Index input and output at each even $M\ge0$ by even spins $0\le\ell\le M$, with $D=2s+M$. Each finite lower triangular section has identity diagonal blocks. I claim that through power $2s+M$ the entries of the transform, its inverse and the forward transform differentiated in initial dimension **after factoring out the initial radial power** are bounded by
\[
                         C_s (1+M)^{C_s}.                        \tag{M13}
\]

Here is a useful conjugation of the equal-external equation. With $\mathscr D=r\partial_r$, $\eta=\cos\theta$, write
\[
 \begin{split}
 L_0&=\mathscr D^2-3\mathscr D-\partial_\theta^2-\cot\theta\,\partial_\theta,\\
 W&=\big[(1-r^2)(1-r^2e^{2i\theta})(1-r^2 e^{-2i\theta})\big]^{-1/2},\\
 a&=\mathscr D\log W=\sum_{q\ge1}r^{2q}(1+2\cos(2q\theta)),\\
 b&=\partial_\theta\log W=-2\sum_{q\ge1}r^{2q}\sin(2q\theta).
 \end{split}
\]
By the uncleared raising operator of §8 of the notes, the doubled quadratic operator is $L=L_0-2a\mathscr D+2b\partial_\theta$. Consequently
\[
 W^{-1} L W=L_0+(\mathscr D-3)a-a^2-\partial_\theta b-b\cot\theta+b^2
     =L_0+\sum_{q\ge1}q r^{2q}(1+4\cos(2q\theta)).                \tag{M14}
\]
For the last equality, the coefficient of $-b\cot\theta$ is
$2+2\cos(2q\theta)+4\sum_{i=1}^{q-1}\cos(2i\theta)$, that of $b^2-a^2$ is
$-(q-1)-4(q-1)\cos(2q\theta)-4\sum_{i=1}^{q-1}\cos(2i\theta)$ by the angle addition formulas. This also checks the limits at the angular endpoints. The key feature of (M14) is that a step of size $2q$ is multiplication by a polynomial of degree $2q$ and norm **at most $5q$**, independent of energy and spin. This operator and its transpose have this bound in $L^2([-1,1],d\eta)$, and an angular index only changes by at most $2q$ by orthogonality. The multipliers $W,W^{-1}$ also have this bandwidth at each step and coefficient norms $O((1+q)^2)$ by multiplying the three binomial series.

Write $c(D,\ell)=D(D-3)+\ell(\ell+1)$. For a column of the conjugated transform based at $(D=2s+M,\ell)$ solve the eigenvector recurrence of (M14) forward from its leading coefficient. For a row of the inverse based at the same indices solve **backwards**, using the left eigenvector equation for $c(D,\ell)$ with the prescribed unit row at height $M$. Here are the required divisor bounds.

* At displacement $2k>0$ forward we have $j\ge\max(0,\ell-2k)$. If $\ell\ge2k$, the smallest possible divisor
$c(D+2k,j)-c(D,\ell)$ is at least $4k(D-\ell+2k-2)\ge 4k^2$. If $\ell<2k$, use $\ell(\ell+1)\le4kM$ to get at least $2k(4s-3+2k)\ge2k^2$. This holds for the real part under a small complex perturbation of $D$, keeping $\Re D>M+1$.
* At displacement $2k>0$ backwards $k\le M/2$, $j\le M-2k$, $|j-\ell|\le 2k$. If $j\le\ell$, then $c(D,\ell)-c(D-2k,j)\ge2k(2M+4s-3-2k)\ge 2k^2$. If $j=\ell+2u$ with $0<u\le k$, use $M\ge\ell+2u+2k$ to lower bound the divisor by
\[
 4(k-u)\ell+4k^2+8ku-4u^2-2u+2k(4s-3)\ \ge\ 2k^2 .
\]

More explicitly, the forward vector at displacement $2k$ is minus the sum of raising maps from earlier vectors, divided componentwise by the forward divisors. The backward vector is the sum over already obtained row entries times the maps **from** the current location, divided componentwise by the backward divisors. Unreachable indices are set to zero, as they contribute no entries to the left eigenvector equation by the spin and degree triangle inequalities. This left eigenvector is the inverse row. It annihilates every earlier column of different eigenvalue, and a column based at an unreachable index has no overlap with it. The divisor bounds exclude equal eigenvalues for reachable earlier indices. At the same height the identity diagonal blocks give the necessary pairing. This argument applies to finite sections and tolerates unrelated eigenvalue degeneracies.

In either direction the Euclidean norm $z_k$ on the orthonormal angular coefficients satisfies $z_0=1$ and
\[
       z_k\le \frac5{2 k^2}\sum_{q=1}^k q z_{k-q}
                \le \frac5{2k}\sum_{i<k} z_i .
\]
Hence $\sum_{i\le k}z_i\le\prod_{j=1}^k(1+5/(2j))=O((k+1)^{5/2})$. Cauchy's inequalities on the indicated disk give the forward derivative bounds, including the second derivative and small real shifts. Composing with $W$ or $W^{-1}$ costs only further polynomial factors. This proves (M13).

Now expand $r^{2s}F_1$ by the inverse transform. The resulting coefficients are the $b_{n\ell}$ of (M1) after changing the Legendre normalization back. Subtract the corresponding $4^{-D}b_{n\ell}\partial_D G_{D,\ell}$ from the second part of (M10). Differentiation of $(4r)^D$ accounts for the whole logarithm. Use the same inverse on the remaining ordinary series to obtain $a_{n\ell}$. Only polynomially many entries occur through each height. Thus (M11), (M13) give the polynomial bound in §1 and (M9) preserves the initial zero segment.


For normal convergence on compact subsets of the two complex variables take $R=\rho(z)$ and $S=\rho(w)$ with branches as in §8 of the notes. On any compact $|R|,|S|\le t<1$. At radial power $E$ and spin $j\le E$, use the expansion of $P_j$ in angular exponentials with nonnegative coefficients summing to one. Its monomials become powers of $R,S$ of exponents $(E\pm j')/2$ with $|j'|\le j$. Thus their absolute values are at most $t^E$. The same reasoning works with small real dimension shifts, and logarithms from differentiation are uniformly bounded on a compact. All polynomial factors in (M13) are absorbed by the strict radius slack. This proves the stated convergence and licenses the series operations.

Finally (M1) agrees with (M3) near the direct Euclidean OPE by construction, and for all real Euclidean radii below one by (M10)–(M12) and continuation on the positive radial segment. For $w=\overline z$ away from the cuts, crossing therefore follows from (M3) since $u,v$ are positive. It holds on $\Omega^2$ by the analytic identity principle (one may start on an open set in the totally real plane $w=\overline z$ and use Taylor coefficients). This proves (M1).



## 8. Positive data

**Proved lower bound on Wick weights.** We will use
\[
          w_{n\ell}=4^D\kappa_{\rm Wick}^2
                       \ \ge\ c_s(1+D)^{-7}.                   \tag{M15}
\]
Here the spin is allowed to be as large as the full Wick translation degree $a=D-2s$. One can compare with the general coefficient formula of Henriksson and van Loon, (2.10), cited in the notes. Here is a derivation using the reference tensor norms in [INTERPOLATION.md](INTERPOLATION.md) §3, keeping track of the spin dependence.

Write $d_{a,j}$ for the coefficient of $P_j$ in $\eta^a$ on allowed spins. For $m=(a+j)/2,\ k=(a-j)/2$,
\[
 d_{a,j}= 2^{-a}\binom ak
                 \frac{(2j+1)4^m}{(2m+1)\binom{2m}m}.
\]
This follows either by Rodrigues' formula and integration by parts or by the Legendre multiplication rule and induction. The final factor lies between $1/(2a+1)$ and $2a+1$, since the central binomial is the largest summand of $4^m$. For $a_1+a_2=a$ and two spins $j_1,j_2$ able to combine to $\ell$,
\[
             d_{a_1,j_1}d_{a_2,j_2}\le(2a+1)^3 d_{a,\ell}.
\]
Indeed $k_1+k_2\le(a-\ell)/2\le a/2$, and the product of binomials is at most $\binom a{k_1+k_2}$ by counting subsets, then at most the binomial for the output spin.

The actual one-particle Gram form on spin $j$ at degree $a$ dominates the reference tensor form by a factor at least
\[
                   \frac{s-1/2}{2(a+1)^2 d_{a,j}}
\]
by the kernel coefficient estimate of [JETS.md](JETS.md) §3, now **dividing** by the reference coefficient on that spin. The comparison for two particles on total spin $\ell$ is therefore at least $c_s/((1+a)^7 d_{a,\ell})$. The comparisons hold on every orthogonal summand of that spin before symmetrization, hence also on symmetric inputs. The quotient map to relative translation tensors has reference operator norm at most $2^a$ as shown in INTERPOLATION. The projected two-field state maps to $\sqrt2(-2)^a$ times the spin projection of a unit-axis reference tensor with squared spin fraction $d_{a,\ell}$. Thus the spin fraction cancels in the quotient lower bound, giving (M15) after restoring the separation factor $2^{4s}$. There is also a polynomial upper bound by positivity and the degree coefficients of the Wick correlator at $\eta=1$, as in JETS §1.

**Proved conversion.** For small $p>0$ put $N=\lfloor c|\log p|^{3/2}\rfloor$ with an arbitrary fixed $c>0$ and use the coefficients in (M1) for $D\le N$. Replace the Wick data by
\[
  D'=D+p\,b_{n\ell}/w_{n\ell},\qquad
  (\kappa')^2=4^{-D}(w_{n\ell}+p\,a_{n\ell}) .                    \tag{M16}
\]
The power of four here uses the **old** $D$. Add the new stress term with squared weight $p$. By (M13)–(M15) the relative coefficient changes and the shifts are at most $p^{3/4}$ for small enough $p$. All couplings squared stay positive. There is a slack of $2s-1>0$ to spinning unitarity in the original tower and of $2s-1$ from the next scalar up to the relevance threshold. Choose the zero segment in §5 large enough to keep changes above the prescribed cutoff also after shifts. The number of changes satisfies the bound in §1.

Expanding each term of (M16) gives exactly $p$ times its term of (M1) at first order. By the forward estimates in §7, the sum of the Taylor errors on a compact is bounded by $C_K p^2$. Indeed the derivatives through order two of $4^{-D}G_{D+\delta,\ell}$ for uniformly small shifts are bounded by $C_K t^D (1+D)^{C_K}$ after possibly increasing $t<1$. The products of the factors from $a,b,w,w^{-1}$ only cost another polynomial factor. The omitted first-order tail above $N$ is $O_K(p\,e^{-c_K N})=o_K(p^2)$. Apply the same argument to the crossed compact, and use (M1) and exact Wick crossing. Cauchy estimates allow any fixed derivatives.

For exact finite tests let $V$ be the finite-dimensional real span of all their block response vectors for **all** even spins and sufficiently high real dimensions ($D>D_*$ and above unitarity). The stress vector is in this span, and the response vectors and their dimension derivatives at unmodified Wick locations above the cutoff span $V$ as well. This is the fixed-$s$ spanning assertion of [TUBE.md](TUBE.md) §B. Here “unmodified” means evaluated at $p=0$. Take finitely many such locations attaining the rank, increasing the lower cutoff beforehand if needed. At these same indices allow extra weight and dimension changes after (M16). At $p=0$ an invertible minor in the subspace $V$ exists, since the original weights are strictly positive. For all small $p$ the inverse of this minor stays bounded and the second derivatives are uniformly bounded on a fixed neighborhood by regularity of these finitely many blocks. All residuals lie in $V$ and are $O(p^2)$ in this finite-dimensional space by the compact estimate. The elementary contraction argument of §8 of the notes therefore cancels the residual by changes $O(p^2)$ in the selected coordinates, preserving every asserted bound for small $p$. Rank zero needs no adjustment. This proves the full positive-data statement.

## 9. Tests and limits

**Numerical and exact diagnostics.** [search/mellin.py](search/mellin.py) tests the Mellin Casimir identity at rational arguments, reconstructs the stress radial coefficients through power 17 by rational arithmetic independently of the radial recursion, and compares them with the checker. It tests the conjugated potential, the forward and inverse divisors, the binomial comparison and the two-contour phase estimates. A small finite pole sum and numerical quadrature test crossing, contour displacement, and the linear contact systems through radial height $2s+4$. See [output/mellin.txt](output/mellin.txt). The contour estimates and infinite coefficient bounds above are analytic. No finite integration or sampled moment is used as a premise.

**Limitation.** The construction uses cancellations in the linearized equation, and its higher-order error need not vanish identically. For example, at each fixed $p$ it leaves the Wick data at all sufficiently high spins unchanged. [SPIN.md](SPIN.md) shows why this last property cannot persist in any full solution with positive stress. All of this supplement is independent of the computer-assisted mixed enclosure.


## 10. A weighted version on the whole analytic domain

**Proved.** For fixed $s,D_*$ as in §1, there exists a finite integer $A$ such that one can attain error $O(p^2)$ in the following weighted norm as well:
\[
  \|U\|_A=\sup_{z,w\in\Omega}(1-T)^A |U(z,w)|,\quad
  T=\max\big\{|\rho(z)|,|\rho(w)|,|\rho(1-z)|,|\rho(1-w)|\big\}.
\]
Here $U=v^s G(u,v)-u^s G(v,u)$ is the full residual. The fixed finite list of compact-open tests can again be met exactly. This version uses $O(p^{-\eta})$ changes for an arbitrarily small prescribed $\eta>0$, with $A$ allowed to depend also on $\eta$. This trades the polylogarithmic number in §1 for control of all points in the norm. It imposes a **large** power of damping at the boundary. See (D19)–(D21) of [DIAGONAL.md](DIAGONAL.md) for a different norm in which error $o(p)$ would be impossible with the leading Wick weight fixed.

Indeed (M13)–(M15) give a common polynomial bound on all scalar factors of $(1+D)$ in (M16). For $D$ up to $N=\lfloor p^{-b}\rfloor$ and $b$ sufficiently small, with $2b<\eta$, the relative changes and shifts are at most $p^{3/4}$. On both channels a monomial of level $k$ in $4^{-D}G_{D+\delta,\ell}$ has exponents of the radial coordinates at least $1/4$ for uniformly small real shifts. Therefore even after up to two dimension derivatives, the logarithms can be absorbed by reserving a fixed $1/8$ power of each modulus, since the radial logarithms have bounded imaginary parts. For angular factors use the positive exponential expansion as in §7. The sum of absolute values at this level is bounded by
\[
              C (1+D+k)^C\,T^{D+k-1}.
\]
The legs cost at most $C(1-T)^{-4s}$ by the inverse radial formula. For any fixed $L$ choose $A$ sufficiently large. Using $(1-T)^a T^{D+k-1}\le C_a (1+D+k)^{-a}$ for $a>0$ and $D\ge1$ gives a summable majorant even with an additional factor $(1+D)^L$ and all the polynomial factors in (M1), (M16) and the second-order Taylor remainders. The omitted first variation then costs at most $C p N^{-L}$, which is $O(p^2)$ if $bL>1$. The Taylor remainder costs $O(p^2)$ directly. The finite coordinate adjustments of §8 have the same order in this norm by the same bounds. This proves the assertion. The weighted norm dominates compact convergence. If any fixed finite number of complex argument derivatives is desired **on compact sets**, those estimates still follow from Cauchy's inequalities.

