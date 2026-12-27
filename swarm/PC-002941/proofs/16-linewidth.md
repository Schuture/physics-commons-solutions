# 16. Resolving the coherent peak in bulk, at fixed contrast

**Proved.** Sections 16–18 give a finer scalar result than the window calculation of Section 10. We obtain the line shape of the actual averaged propagator and the decay of the coherent amplitude on its attenuation time scale. This result applies to $d=2,3$ for (8.1), **also to the version without Bragg peaks** in Sections 14–15. Use (5.3), including its longitudinal elastic realization, and any fixed $\lambda\in(-1,\infty)\setminus\{0\}$. The example in dimension two includes the electromagnetic polarization perpendicular to the plane. All lengths, label laws, radii and contrasts are fixed in this limit.

## 16.1 The result

Write
$$
 p=\kappa n,\quad |n|=1,\qquad m^2=1+\lambda\bar I,\qquad
 t=\kappa^4,\quad \Gamma=t^2\kappa^{d-2}=\kappa^{d+6}.
$$
The letter $t$ in Sections 16–18 denotes this small parameter. Use the variance $\sigma^2>0$ in (10.9). Define
$$
       C_*=\lambda^4 m^{-8}\sigma^2,\qquad
       c_*=\frac{\pi s_d C_*}{2(2\pi)^d}.
 \tag{16.1}
$$
In the stationary representation of Section 8.2 put
$$
      G_p(z)=\langle 1,(|D+p|^2-z w)^{-1}1\rangle .
$$
We specify a real $E_*(p)=\kappa^2/m^2+O(\kappa^4)$ in (16.11) below. At **every** fixed direction $n$, for $\operatorname{Im}\zeta>0$,
$$
 \boxed{\displaystyle
       \lim_{\kappa\downarrow0}\Gamma G_p(E_*+\Gamma\zeta)
                            =-\frac1{m^2\zeta+i c_*}.}
 \tag{16.2}
$$
Equivalently, for a unit plane displacement prepared in the medium, the coherent positive-frequency signal $A_p(s)$ in physical time $s$ satisfies
$$
 \begin{split}
 A_p(s)&=\langle w^{-1},e^{-is\sqrt{H_p}}1\rangle_{w},\qquad
                         H_p=w^{-1}|D+p|^2,\\
 \boxed{\displaystyle
    e^{is\sqrt{E_*}} A_p(s)\ \longrightarrow\ e^{-(c_*/m^2)|T|},
                   \qquad s=\frac{2\sqrt{E_*}}{\Gamma}\,T .}
 \end{split}
 \tag{16.3}
$$
The limit holds uniformly for $T$ in compact sets. The signal is the ensemble mean with the phase of the input plane removed, by (8.2)–(8.5) and the spectral calculus. Its cosine part is the response with zero initial velocity. The corresponding amplitude decay scale in inverse time is
$$
             \frac{c_*\Gamma}{2m^2\sqrt{E_*}}
            \ \sim\ \frac{\pi s_d}{4(2\pi)^d}
                       \lambda^4 m^{-9}\sigma^2\kappa^{d+5}.
 \tag{16.4}
$$
In particular, for all sufficiently small $\kappa>0$, the modulus has fallen below $1/2$ by physical time $(2\sqrt{E_*}/\Gamma)(m^2/c_*)\log 3$. These statements are in the infinite medium. They describe a low-frequency scaling limit with an explicit nonzero linewidth. They leave open the decay law for arbitrarily late times at one fixed wavelength. They also do not assert a meromorphic continuation through the spectrum.

The proof uses a smooth separation of high frequencies and an expansion on the remaining shell with a self-consistently chosen second-order term. Organizing the expansion by cancellations of immediate repeated scattering and gains from crossings is related to work on quantum kinetic limits. Compare Erdős and Yau, [Theorem 1.1](https://arxiv.org/pdf/math-ph/9901020), and Erdős, Salmhofer and Yau, [Theorem 8.4 and Lemma 8.5, (8.11)–(8.12)](https://arxiv.org/pdf/math-ph/0512014). Their settings involve different random potentials, scaling and observables. We give the needed estimates below, including the summation over general cumulants. Only the scalar resolvent on the upper side of the scaled line and its spectral measure are required, which simplifies the graph estimates.

## 16.2 Exact smooth separation and a finite high-frequency expansion

Write $V=I-\bar I$, $B=\lambda z V$, $A=|D+p|^2-m^2z$. Choose a smooth real radial function $\chi$ on $\mathbb R^d$, equal to one on $|s|\le2$ and zero on $|s|\ge3$, between zero and one. In this proof its argument is a rescaled vector, distinct from Section 1. For example one may make the transition with the integral of the even bump from Section 1 rescaled to $[2,3]$. Write $X=\chi((D+p)/\kappa)$ and use
$$
       R_H=(1-X^2)A^{-1},\qquad
       \mathcal U= X B (\mathbf1-R_H B)^{-1} X .
$$
The high symbol is regular on the complex disk $|m^2z-\kappa^2|<\kappa^2/2$, with zero understood in its removed region. We first verify
$$
                G_p(z)=\langle 1,(A-\mathcal U)^{-1}1\rangle .
 \tag{16.5}
$$
Indeed for the solution $\psi=(A-B)^{-1}1$ set $u=A^{-1}X(1+B\psi)$. Then $\psi=Xu+R_H B\psi$ because $R_H1=0$. Eliminate $\psi$ to get $(A-\mathcal U)u=1$. We have $\langle1,\psi\rangle=\langle1,u\rangle$ as $X1=1$. These operations use $\operatorname{Im}z>0$ and the inverses verified next.

Choose a fixed real radial cutoff $\theta$ equal to one near zero and supported in $|q|\le\rho<K/3$. Split $R_H=R_s+R_f$, with $R_f$ of symbol $(1-\theta(q))/(|q|^2-m^2 z)$ at physical frequency $q=D+p$. For sufficiently small $\kappa$, $R_s$ is supported on $2\kappa\le |q|\le\rho$ and has norm $O(\kappa^{-2})$, while $R_f$ has norm $O(1)$. The exact gap gives
$$
               X B X=X B R_s=R_s B X=R_s B R_s=0
$$
by the support calculation of Section 10.1, shifting the two low supports together by $p$. Since $\|B\|\le C\kappa^2$, we have $\|R_H B\|\le C$ and $\|(R_H B)^2\|\le C\kappa^2$. This proves the inverse and its geometric expansion. In $\mathcal U$ a surviving word with $l$ occurrences of $B$ has $l\ge2$ and at most $\lfloor(l-2)/2\rfloor$ occurrences of $R_s$ among its $l-1$ intervening inverses. Keep all these words for $2\le l\le6$, writing $U$ for the resulting operator. Thus
$$
 \|\mathcal U\|+\|U\|\le C t,\qquad
               \|\mathcal U-U\|\le C\kappa^{10}=o(\Gamma).
 \tag{16.6}
$$
This follows by summing $C^l\kappa^{2l-2\lfloor(l-2)/2\rfloor}$. The two operator functions have adjoint symmetry under $z\mapsto\bar z$ (the surviving set is reversal invariant) and derivatives of norm at most $C\kappa^2$ on a smaller disk by analyticity. Hence $-\operatorname{Im}(A-U)$ and $-\operatorname{Im}(A-\mathcal U)$ are bounded below by $(m^2-C\kappa^2)\operatorname{Im}z$ upstairs there. This proves invertibility with norm bounds on the inverses by $C/\operatorname{Im}z$, as in (10.5), now on the domain of $|D|^2$. In (16.2) replacing $\mathcal U$ by $U$ therefore costs $o(1)$ for fixed $\zeta$.

## 16.3 A random integral kernel with controlled cumulants

Each retained operator before the two $X$ factors lifts in physical coordinates to a random kernel made by multiplying by $B$ and convolving with the scalar kernels of $R_s,R_f$, with the plane phase included in the input and output fields as in (8.2). Divide the sum of these physical kernels by $t$ and denote the resulting kernel by $L(\xi;x,y)$. It is covariant under integer translations of the two spatial variables and the labels. Denote its periodic mean by $\bar L=\mathbb E_\xi L$, and its centered version by $L^\circ=L-\bar L$. For real momenta $q',q$ write
$$
 \begin{split}
 B_j(q',q)&=\int_{x\in Q_j}\int_{\mathbb R^d}
     e^{-iq'\cdot(x-j)} L(\xi;x,y)e^{iq\cdot(y-j)}\,dy\,dx ,
                  \qquad Q_j=j+[0,1)^d ,\\
 b_j(q',q)&= B_j(q',q)-\mathbb E_\xi B_j(q',q),\\
 \mu(q,z)&=t\chi(q/\kappa)^2\,\mathbb E_\xi B_0(q,q),\\
 \mathcal H(q,q';z)&=\sum_{j\in\mathbb Z^d}e^{i(q-q')\cdot j}
                 \mathbb E_\xi[b_0(q,q') b_j(q',q)] .
 \end{split}
 \tag{16.7}
$$
The indices on $B_j$ here denote integrated kernels, different from the multiplication $B$. Dependence on $\kappa,z$ is suppressed in the first two lines. In the fourth line there is **no conjugation** because the two insertions refer to the same retarded resolvent. For real $z$ the covariance in this convention is the scattering power, with the directions reversed between the two factors.

Between the two low cutoffs the mean kernel acts as a diagonal multiplier. Indeed a periodic mean maps a physical mode at $q$ to that mode times a periodic function whose constant Fourier coefficient is $\mathbb E_\xi B_0(q,q)$. The two supports cannot differ by a nonzero reciprocal vector. This applies also in the stationary representation. To check directly, first fix each convolution displacement in the mean kernel. Multiplication by the resulting bounded periodic coefficient between the low cutoffs retains only its constant term by the Fourier representation in Section 8.2. Approximate by bounded trigonometric averages converging in $L^2$ and use boundedness to pass strongly on inputs. Then integrate over the displacements using the absolute kernel bounds below. Thus
$$
                U=\mu(D+p,z)+W,\qquad W=t X L^\circ X ,
 \tag{16.8}
$$
where physical kernels in stationary expressions act on lifted fields. Both terms have norm at most $Ct$.

Here are the precise bounds required from this representation. On compact sets of the scaled momenta $u=q/\kappa,u'=q'/\kappa$, the functions $\mu(\kappa u,z)/t$ and $\mathcal H(\kappa u,\kappa u';z)$ are uniformly smooth, with each fixed order of derivatives bounded. They are analytic in $z$ on the disk of Section 16.2. The mean has adjoint symmetry, since the uncentered physical kernel has that symmetry and the mean is periodic. Moreover as $\kappa\to0$, $m^2z/\kappa^2\to1$,
$$
                   \mathcal H(\kappa u,\kappa u';z)
                           \longrightarrow C_*
              \quad\text{in each fixed }C^l .
 \tag{16.9}
$$
For $r\ge2$ we use the joint cumulant of $r$ such centered $b_j$ variables at possibly different momenta and at $z$ or $\bar z$. Define it by the coefficient of $s_1\cdots s_r$ in the formal log of $\mathbb E\prod_{i=1}^r(1+s_i b_{j_i})$. It is multilinear and zero if the variables split into two independent nonempty groups, by taking the log of a product. Exponentiating gives the moment as the sum over partitions of the product of cumulants on the blocks. With one anchor fixed, we have
$$
   \sum_{j_1,\ldots,j_{r-1}}\sup_{\rm momenta}
           |\operatorname{cum}(b_{j_1},\ldots,b_{j_{r-1}},b_0)|
                            \le (C r)^{C r}.
 \tag{16.10}
$$
This estimate also holds without the supremum if all momenta are fixed. The dependence on the block size, and the absence of any power of $\kappa^{-1}$ in the estimate, will both be used.

### Proof of the kernel bounds

The physical convolution kernels of $R_f,R_s$ have $L^1$ norms at most $C,C\kappa^{-2}$ respectively. With weights $(1+\kappa |y|)^l$ the same holds with constants depending on $l$. In fact for $R_f$ one can use $(1+|y|)^l$. This follows by the frequency annuli used in (9.3): a smooth part at frequency radius $b$ with symbol derivatives bounded by $C_j b^{-2-j}$ has kernel bounded by $C_M b^{d-2}(1+b|y|)^{-M}$. Sum the masses $C b^{-2}$ dyadically above a fixed radius for $R_f$ and between constant multiples of $\kappa$ and a fixed radius for $R_s$. The symbol cutoffs at the first and last annuli obey exactly these derivative bounds by rescaling. Complex $z$ in the indicated disk maintains them. This proves absolute integrability of the word kernels, uniformly per unit output volume, also with fixed moments of the scaled internal displacements. In the estimates on $L$ sum the same powers of $\kappa$ as in (16.6) and divide by $t$. All terms with at least three $B$'s have an extra factor $O(\kappa^2)$ after this division.

For each of $r$ words fix the internal displacement vectors between its successive multiplications. Regard the free kernels and scalar prefactors as weights of their integration. What remains for each word is an integral on its anchor cube of at most six translates of $V$, multiplied by phases of modulus one. This random variable is uniformly bounded. For the given displacements there is a set of at most $6\cdot 2^d$ relative cube indices, independent of the anchor translation, such that if labels within lattice distance $R$ of all those cubes are retained, freezing the others has error at most $C e^{-c\sqrt R}$. Indeed each translate of the integration cube meets at most $2^d$ cubes in positive volume. On each, agreement of labels to distance $R$ gives the indicated uniform $L^1$ error in $V$ by (C4) or (14.5) and the volume of changed collars (balls meet a bounded enlargement only). Telescope the product. This estimate also holds with centered inputs by centering the local approximant. For a fixed $z,\kappa$ the phases are smooth to all orders in momenta. For derivatives in scaled momenta the extra bound is a polynomial of fixed degree in one plus the sum of scaled internal lengths.

With these relative sets translated to their anchors, connect two words if their two sets approach within distance $R$. Let $R_*$ be the smallest nonnegative integer $R$ for which this graph is connected. At $R_*>4$ the approximants of radius $\lfloor R_*/4\rfloor$ separate into independent groups. The formal log definition bounds a cumulant of uniformly bounded variables by $(C r)^{C r}$ (expand the log, with at most $r^r$ assignments per power). By multilinearity the original cumulant is thus bounded by $(C r)^{C r} e^{-c\sqrt{R_*}}$, adjusting constants at small radii. For fixed internal displacements the number of relative anchor choices with $R_*\le R$ is at most
$$
                       (C r)^{C r}(1+R)^{d(r-1)} .
$$
Indeed choose a rooted tree on the words by specifying each parent, choose the two members of the relative sets used for each edge, then each child has at most $C(1+R)^d$ translations relative to its parent. Summing over $R$ against the stretched exponential is bounded by another $(C r)^{C r}$ by the integral of a polynomial times $e^{-c\sqrt R}$ (substitute $\sqrt R$). Integrate the absolute free-kernel weights for each word, which cost at most a constant per word, to prove (16.10). The supremum over real momenta is allowed since the bound was uniform before integrations.

For $r=2$ the differentiation of the lattice phase in (16.7) costs powers of $\kappa |j|$. These are bounded by fixed moments of the scaled internal lengths and $1+R_*$ by connectivity. This proves the asserted scaled derivative bounds. For each fixed $r$ analogous estimates allow any fixed number of derivatives and polynomial anchor weights at fixed $\kappa$. In particular all such Fourier series are smooth. Only the two-$B$ word is needed for the limit (16.9). It has one fixed high kernel $R_f$, converging with its moments to the multiplier $(1-\theta(q))/|q|^2$ by the same estimates and the resolvent identity for the symbols. The scaled phase derivatives of positive order now tend to zero since the unscaled moments are bounded. At zero momenta the limiting anchored variable is the integral on its cell of $\lambda^2 m^{-4} V r_0(D)V1$ in the notation of (10.7), with $\theta_h=1-\theta$. The gap makes this independent of the choice of that cutoff. Thus the limiting covariance sum is exactly $\lambda^4m^{-8}\sigma^2$ by (10.9). This proves (16.9).

## 16.4 Choice of real center

With the same smooth cutoff as above put
$$
 \begin{split}
 b_*+i c_* &= C_*\int_{\mathbb R^d}
             \frac{\chi(v)^2}{|v|^2-1-i0}\frac{dv}{(2\pi)^d},\\
 \kappa^2-m^2 E_0-\mu(p,E_0)&=0,\qquad
 E_*= E_0-\Gamma b_*/m^2 .
 \end{split}
 \tag{16.11}
$$
Take the real root near $\kappa^2/m^2$. It exists and is unique on the smaller disk's real interval by the size $O(t)$ and $O(\kappa^2)$ derivative of $\mu$, from (16.7) or the preceding analytic bounds. The first integral is the upper-side limit in the spectral parameter. Its real part uses the symmetric principal value in $|v|^2-1$, and the imaginary part agrees with (16.1) by radial integration. The term containing $b_*$ includes the real contribution from the low shell. Real high-frequency shifts, which can be larger than the linewidth, are included in the defining equation for $E_0$.

**Numerical.** [check_resolvent.py](../scripts/check_resolvent.py) tests smooth separation, power counting for (16.6) and the two sides of the radial limit on finite or explicitly integrable examples. Section 17 establishes the estimate on the remaining random operator, without assuming that an averaged second-order expression closes the equations.
