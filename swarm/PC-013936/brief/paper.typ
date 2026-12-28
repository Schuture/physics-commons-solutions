#set document(title: "A sixth-cumulant deficit in atom counts after a Lieb–Liniger quench")
#let ink = rgb("#112d39")
#let teal = rgb("#00655f")
#let rust = rgb("#aa401a")
#let grey = rgb("#45606b")
#let pale = rgb("#eaf5f3")
#let small(body) = text(size:9pt,fill:grey,body)
#let cap(body) = block(width:100%,above:2pt,below:8pt)[
  #set par(leading: 3.2pt)
  #text(size:9.4pt,fill:grey,body)
]
#let strip(title) = block(width:100%,above:0pt,below:10pt)[
  #text(size:10pt,weight:"bold",fill:teal,tracking:.8pt,upper(title))
]
#let lead(body) = text(weight:"bold",fill:teal,body)
#let boxeq(body) = block(width:100%,inset:(x:11pt,y:7pt),above:9pt,below:9pt,fill:pale,stroke:(left:2.2pt+teal),body)
#set page(paper:"a4",margin:(top:21mm,bottom:20mm,x:22mm),
 header:[
   #small[Statistical physics  /  Quantum quenches #h(1fr) Ballistic fluctuation theory]
   #v(-3pt)
   #line(length:100%,stroke:.45pt+rgb("#a0babc"))
 ],
 footer:context [
   #line(length:100%,stroke:.45pt+rgb("#a0babc"))
   #v(-3pt)
   #small[Interval atom counts in the Lieb–Liniger gas #h(1fr) #counter(page).display("1") #h(3pt) / #h(3pt) #counter(page).final().first()]
 ])
#set text(font:"Libertinus Serif",size:11.7pt,fill:ink,lang:"en")
#set par(leading:5.35pt,spacing:8pt,justify:true)
#show heading.where(level:1): it => block(width:100%,above:0pt,below:10pt)[#text(size:20pt,weight:"bold",it.body)]
#show heading.where(level:2): it => block(width:100%,above:12pt,below:6pt)[#text(size:13pt,weight:"bold",fill:teal,it.body)]
#show math.equation.where(block:true): set block(above:7pt,below:7pt)
#let avg(x) = math.lr($⟨ #x ⟩$)
#let ket(x) = $bar.v #x ⟩$
#let plus(x) = math.lr($⟨ #x ⟩$)
#let refno(x) = text(fill:teal,size:9pt)[#h(2pt)\[#x\]]
#let calC = $cal(C)$
#let dmu = $dif k/(2pi)$
#let sen = $op("sgn")$

#block(above:0pt,below:10pt)[
 #set par(leading:5pt)
 #text(size:24pt,weight:"bold")[A sixth-cumulant deficit in atom counts \ after a Lieb–Liniger quench]
]
#text(size:12.2pt)[
Can stationary currents predict how a quench changes the probability of a rare atom count? In the paired ballistic theory, the initial rate is strictly below the stationary-current prediction for every nonzero real bias. The first discrepancy is in the sixth cumulant. The same calculation yields the whole slope from one half-line equation and locates a nonanalyticity in the stationary prescription.
]

== One count at the final time

Start in a uniform zero-momentum condensate at density $d$. Suddenly switch on the interaction $2 c delta(x)$, $c>0$, with dispersion $k^2$. Let $F_X(T,lambda)=log avg(e^(lambda Q_([0,X])(T)))$ after the thermodynamic limit. The initial count is Poisson, so $F_X(0,lambda)=X d(e^lambda-1)$. The target is
$ g(lambda) = lim_(T->infinity) lim_(X->infinity) (F_X(T,lambda)-F_X(0,lambda))/(2T). $
The two ends are already included. We use the same symbols for the Euler predictions. The results below are #lead[theorems of the paired ballistic variational principle] proposed by Horváth and Bertini#refno[1]. Their applicability to the microscopic unitary limit is a physical hypothesis.

== The law

Put $v=2k$, use $avg(u)=integral u(k) frac(dif k,2pi)$ from now on, and let $K$ have kernel $frac(2 c,c^2+(k-q)^2)$ in this measure. On the positive half-line write $K^-(k,q)=K(k,q)-K(k,-q)$. The two reservoirs have densities $d_L=d$, $d_R=d e^lambda$. Write $p(y)=log(1+e^y)$, $N=p'$ and use the condensate-quench filling#refno[3]
$ n_j = N(ell_j), quad ell_j=-mu_j+K p(ell_j), quad
  mu_j=log frac(k^2(k^2+c^2/4),d_j^2 c^2), quad j=L,R. $
The following equation gives the entire prediction at each finite real field.
#boxeq[
 $ Z=-log (sqrt((1-n_L)(1-n_R)) + sqrt(n_L n_R) e^(-K^- Z)), quad
    g=-2 avg(v Z)_+ . $
]
The subscript $+$ restricts the integral to $k>0$. The map contracts on bounded nonnegative functions. In the comparison with the stationary ballistic fluctuation theory (BFT) used in Horváth, Doyon and Ruggiero#refno[2],
$ (g-f_"dyn")^((6))(0) = -300 cal(C), quad cal(C)>0 . $
Orders one through five agree. The coefficient depends only on unbiased thermodynamic data, given on page 4.

#image("deficit.svg",width:100%)
#cap[*Figure 1.* Magnitude of the first correction, divided by $d^2$. Certified radii are below $10^(-8)$, smaller than the symbols. In these units the effect at $c slash d=3$ is over thirty times that at $0.5$, the coupling used in Figs. 2–3 of Ref. 2.]

#pagebreak()
#strip[01   /   The measured interval]
= Keeping the two partners together

A rapidity pair is produced locally. The available density of states depends on the occupations. The displacement of the cut also depends on them. A trajectory coordinate handles both dependences, provided that the two signs share a single fluctuating field.

== The input to the calculation

Set $n=n_L$, $ell=ell_L$, $mu=mu_L$. For a local filling $m$ use $h_m=(1-K m)^(-1) 1$ and $w_m=(1-K m)^(-1)v$, with $m$ inside operators acting by multiplication. In our measure the particle density is $rho=m h_m$, its current $m w_m$ and its velocity $w_m slash h_m$. For $m$ even at time zero the quench action of Ref. 1 is
$ I[m]=1/2 avg(h_m cal(D)(m || n)), quad
  cal(D)(m || n)=m log (m/n) + (1-m) log ((1-m)/(1-n)). $
This follows by substituting $ell=-mu+K p(ell)$ into the Bernoulli relative entropy and using symmetry of $K$. The factor one half counts a pair once. Maximize the final number times $lambda$ minus the initial spatial integral of $I$, subject to the conservation laws. The cost is infinite for unpaired initial fields. This is the only optimization needed.

== Changing coordinates

For each rapidity use a function $f_k(y)$ and its primitive $H_k(y)=integral_0^y f_k(z) dif z$. In trajectory coordinates#refno[4,5] the forward dynamics is
$ Y=x-v t+K H(Y), quad m(k,x,t)=f_k(Y_k(x,t)), quad rho=partial_x H(Y). $
Evaluation is componentwise in rapidity. Differentiation gives $partial_x Y=h_m$, $partial_t Y=-w_m$ and thus the continuity equation. At $t=0$ the coordinate is the same for $k$ and $-k$, so $f_k=f_(-k)$. The spatial Jacobian cancels $h_m$ from the cost. With $A=Y(0,T)$ and $B=Y(X,T)$ the problem becomes
#boxeq[
 $ cal(F)=sup_f {lambda avg(H(B)-H(A)) - avg(integral_"line" cal(D)(f_k(y) || n(k)) dif y)_+}. $
]

#image("intervals.svg",width:100%)
#cap[*Figure 2.* For $k>0$ the two segments select the initial atoms ending in the measured interval. The labels underneath give the single source on the pair field in the entropy bound on page 3. The gap source can be nonzero even though neither partner there is counted directly.]
The ends obey $A_+ <= A_-$, $B_+ <= B_-$ and $A_± < B_±$, with signs denoting evaluation at $±k$. For example the difference $A_- - A_+$ is $4k T$ dressed by $K^-$ times the secant slope of their common primitive. Both factors are nonnegative. This ordering leaves precisely the two interleavings in the figure.

#pagebreak()
#strip[02   /   The variational argument]
= Optimizing through the moving cuts

Use a multiplier $a(k)$ and its reflection $(J a)(k)=a(-k)$. Define $Phi(u)=p(ell+u)-p(ell)$ and a single source $psi$ on the pair field. It jumps up by $a_±$ at $A_±$ and down by $a_∓$ at $B_±$. For either interleaving,
$ f psi-cal(D)(f||n)=Phi(psi)-cal(D)(f||N(ell+psi)). $
Let $s=a_+ + a_-$, $r=a_+ - a_-$. The integral of $Phi(psi)$ over the line is the larger of two affine functions $b_+ (B_- - A_+)+b_- (B_+ - A_-)$, where
$ b_+=Phi(a_+), quad b_- = cases(
 Phi(s)-Phi(a_+) & "overlap",
 Phi(a_+)-Phi(r) & "gap"). $
Indeed, the gap form minus the overlap form is $(A_- - B_+) Delta$, with $Delta=Phi(s)+Phi(r)-2Phi(a_+)>=0$ by convexity.

== Upper bound and saturation

For each choice of branch as a function of $k>0$ solve $a=lambda+K b$. The integral of $f psi$ equals $avg((J a) H(B)-a H(A))$. Substituting $A=-v T+K H(A)$ and $B=X-v T+K H(B)$ cancels every primitive term by transposition. For the branch pattern of the trial profile the objective is exactly
$ X avg(b) + 2T avg(v b) - avg(integral_"line" cal(D)(f || N(ell+psi)) dif y)_+ . $
Conversely fix a choice of branches and solve for the endpoints with $f=N(ell+psi)$. The final cost vanishes. If the actual order differs, taking the larger affine form only increases the objective. Thus the answer is the maximum of $X avg(b)+2T avg(v b)$ over branch patterns.

The existence proofs use a decaying filling envelope $nu$ with $norm(K nu)_infinity<1$. For the multiplier, the absolute Jacobian before $K$ takes ordered nonnegative pairs to ordered pairs and bounds the output sum by the input sum times $nu(k)$. For the endpoints, convolution maps a large closed ball of bounded corrections into a compact subset of itself. The argument allows both partners to be on the same side of a cut.

== Fast pairs and the slope

The separation $B(-k)-A(k)$ is $X+2T v$ dressed by the mean filling between those ends. The effective velocity of any such filling increases strictly. Hence the only choice is a cutoff $q$, with overlap below $q$ and gap above. For large $X slash T$ its maximizing value is $q=X/(4T)+O(T slash X)$. In fixed units, using $n ∼ (d c)^2 k^(-4)$ at large momentum, the gain over the all-overlap solution is
$ (d c)^2(e^lambda-1)^2 integral_(X/(4T))^infinity frac(4 T k-X,k^4) frac(dif k,2pi)
   +O(lambda^2 T (T slash X)^4). $
In the all-overlap solution $s=ell_R-ell_L$ and $avg(b)=d(e^lambda-1)$. Putting $Z=(b_- - b_+) slash 2$ gives the equation on page 1. The gain above is of order $T^3 slash X^2$, so $g=avg(v b)$ even with unbounded velocities. The estimate holds after any fixed number of field derivatives, with the error differentiated as an analytic remainder.

== Two signs, with distinct roles

Define $S=op("sgn") k$, $l_S=ell_L$ at positive $k$ and $ell_R$ at negative $k$. Using $s=ell_R-ell_L$, rewrite the all-overlap pressure as
$ b=P(a), quad P(y)=S[p(l_S+S y)-p(l_S)]. $
The #lead[bare sign] selects both the reservoir and the direction of the tilt in this identity. Neither was imposed on trajectories in the partitioning experiment.
#pagebreak()
#strip[03   /   The first difference]
= Resolving the strip of changing velocities

At the left edge the stationary BFT prescription in Eqs. (21)–(23) of Ref. 2 starts with the two reservoirs selected by a #lead[dressed sign]. With $t in [0,1]$ denoting fraction of the tilt, independent of the physical time $T$, put $m_t=N(l_t)$, $h_t=h_(m_t)$, $W_t=w_(m_t)$ and $s_t=op("sgn") W_t$. Then
$ l_0=ell_L+(ell_R-ell_L) bold(1)_(W_0<0), quad
  partial_t l_t=lambda s_t h_t, quad
  f_"dyn"=lambda integral_0^1 avg(v m_t h_t) dif t . $
The initial jump stays in the log odds while the sign in the tilt evolves. For the unbiased gas put $h=h_n$, $w=w_n$, $R=(1-K n)^(-1) K$, $chi=n(1-n)$, $H_0=h(0)$ and
#boxeq[
 $ alpha=lim_(k->0) frac(chi(k),k^2), quad M=w'(0), quad
   Gamma=[R(chi h abs(w))](0), quad b_* = Gamma/M, quad
   cal(C)=frac(alpha H_0^2 Gamma^4,2pi M^3). $
]
All inputs to $cal(C)$ are strictly positive. In particular the condensate drive gives $alpha>0$ and $n(0)=1$. Take $lambda>0$. The spliced reservoirs give $W_0(0)=-lambda Gamma +O(lambda^2)$, and dressing gives $partial_t W_t=lambda R_t[m_t(1-m_t) h_t abs(W_t)]$. The zero moves as $k=b_* lambda (1-t)+O(lambda^2)$.

== Feedback of the swept strip

Compare the branches at the same integrated charge $A_t=lambda integral_0^t h_z dif z$. For $B=lambda integral_0^1 m_t h_t dif t$ one has $A_1=lambda+K B$. Subtract $P(A_1)$ to form
$ r=B-P(A_1)=lambda integral_0^1 h_t[m_t-N(l_S+S A_t)] dif t. $
The difference $B-b=r+bar(m) K(B-b)$ uses the secant $bar(m)$ of $P$ between $a$ and $A_1$. Hence $f_"dyn"-g=avg(w_(bar(m)) r)$. This includes the response outside the strip. Inside it $r=O(lambda^2 chi)$, so $A_1-a=O(lambda^5)$. Because $P'(a)=N(l_S+S a)$ is *even*, $w_(bar(m))=M k+O(lambda^2)$ near the moving zero.

#image("strip.svg",width:100%)
#cap[*Figure 3.* Left, the negative part of the tilt lasts to $t=1-x$. Right, the area below each curve is the leading coefficient in units of $cal(C)$.]
At $k=b_* lambda x$, $0<x<1$, the log-odds mismatch is $2lambda H_0 max(x,1-t)+O(lambda^2)$ apart from endpoint strips of width $O(lambda^2)$ in $k$. Two field powers, two hole powers, the strip width and the linear weight give
$ f_"dyn"-g=cal(C) lambda^6 integral_0^1 x^3(1+x^2) dif x +O(abs(lambda)^7)
  =5/12 cal(C) lambda^6+O(abs(lambda)^7). $
The negative-field result follows by reflection and exchange of the densities. At fixed geometric mean density $d_m=d e^(lambda slash 2)$ the shift of the zero has no quadratic term. The next logistic response adds $-cal(C)_m h_m(0) abs(lambda)^7 slash 7$ to the gap, where both equilibrium quantities are evaluated at $d_m$. The BFT prediction has unequal one-sided seventh derivatives.

#pagebreak()
#strip[04   /   Interpretation]
= What survives of the preparation?

== A check using only one edge

Prepare the right side at density $d e^eta$ and count transfer into it with field $beta$. In the trajectory coordinate let $y=-Y(0,1)$ and reverse the initial axis, so $u>0$ labels the left reservoir. Let $I_y(u)$ be the oriented indicator from 0 to $y$. The transferred number per unit time and rapidity is $q(k)=integral I_(y(k))(u) f_k(u) dif u$, with $y=v+K q$. In the relative entropy the reference is $n_L$ at $u>0$, $n_R$ at $u<0$. The source of the pair is $a_+ I_(y_+) + a_- I_(y_-)$.

At $eta=beta=lambda$ the integrated pressure of this source equals $b_+ y_++b_- y_-$ in *all three* cases $y_+ >= 0 >= y_-$, $y_- >= 0$, $y_+ <= 0$. This follows from $a_+ + a_- = ell_R - ell_L$, which translates the two reservoir pressures into each other. A saturating trial has the even common filling $P'(a)$ between the ends and the reference outside. Its $y$ is odd. The bound includes both ways the two partners could cross in the same direction.

At fixed $eta$ and infinitesimal $beta$ one probes a different response. Linearizing the two signed segments produces a cross term proportional to their common length when both have the same direction. On the Euler scale it adds $cal(C) eta^4 slash 6 + O(abs(eta)^5)$ to the stationary integrated-current variance per unit time. For positive distinct times $t,t'$ the extra current covariance starts with
$ cal(C) eta^4 frac(4 t t'(t-t')^2,(t+t')^5). $
The excess variance is positive. On the diagonal the rest of the mixed responses reverse its contribution to the interval slope. A variance alone cannot determine the sixth derivative.

== Which operators are ordered?

Let $Q_0,Q_T$ denote the interval numbers at the two times. For $Z_lambda=avg(e^(lambda Q_0))$ in the initial state $ket(Omega)$ set $ket(Omega_lambda)=e^(lambda Q_0 slash 2) ket(Omega) slash sqrt(Z_lambda)$. At finite volume one has exactly
$ frac(avg(e^(lambda Q_T)),Z_lambda)=
  ⟨Omega_lambda| e^(-lambda Q_0 slash 2)e^(lambda Q_T)e^(-lambda Q_0 slash 2)|Omega_lambda⟩ . $
The ordered product in the proposal of Travaglino et al.#refno[6] has the entire initial exponential on one side. Using its two bulk states and bare sign in the logarithm selects the physical dressed splice $l_0$ on page 4, then fixes the tilt sign to $S$. Replacing $max(x,1-t)$ by 1 gives
$ f_"fixed"-g=1/2 cal(C) lambda^6+O(abs(lambda)^7) . $
This tests a specified extrapolation to the interval protocol. For the quantum product a phase twist $e^(i theta Q_0)$ supplies an independent check. With the twist applied to each preparation, the ordered ratio equals the one-time ratio at $theta+i lambda slash 2$. Taylor expanding their logs at zero and integrating over $theta$ gives identical phase-averaged coefficients at every finite volume, by periodicity. An equality at one fixed phase would need further control.

== The strict sign at finite fields

Both stationary prescriptions exceed $g$ for every nonzero real field. For positive fields, freeze the BFT sign at an intermediate tilt and continue with that sign. Delaying the freeze increases the integrated current since the continued dressed velocity is positive at the old zero. Even freezing at the start yields a strict excess. Its pressure at the paired charge has positive residual on the initial splice strip, and the transposed velocity there is positive by comparison with an even filling. The full argument in global-sign.md also proves global existence of the BFT flow.

As a control, use the same optimization on *unpaired* homogeneous fluctuations of the stationary input $l_0$. With independent signs of rapidity, the pressure maximizes over the two orientations at each rapidity. This gives a generator $U$ (see unpaired.md). In units of $cal(C)$ the sixth derivative of $g-U$ is $-360$, and that of $U-f_"dyn"$ is $+60$. Only their sum gives the interval correction relative to the stationary flow.

#pagebreak()
#strip[05   /   An independent measurement]
= A junction with definite atom numbers

== A difference in the variance

Prepare the two halves separately in uniform condensates of densities $d_L < d_R$, each with a fixed number. Join and quench in a box with open ends. Denote by $Q_R$ the right count and by $N_R$ its initial eigenvalue. In this preparation, exactly at finite volume,
$ avg(e^(beta Q_R(T))e^(-beta Q_R)) = e^(-beta N_R) avg(e^(beta Q_R(T))) . $
The same holds for the symmetric product. This tests the ordered observable of Ref. 6 by measuring a single final count. The homogeneous interval problem on page 1 has no such initial measurement or division into separate condensates.

For the thermodynamic junction, let $H,W$ be the dressed charge and velocity numerator of the *initial* zero-ray state on page 4, with zero $kappa>0$. On $0<k<kappa$ both signs come from the right. Put $chi_R=n_R(1-n_R)$. At fixed preparation the variance predictions per unit time satisfy
$ V_"paired" - V_"BFT" &= 2 avg(bold(1)_(k<kappa) abs(W_+) chi_R H_+ H_-)_+, \
  V_"BFT" - V_"fixed" &= 2 avg(bold(1)_(k<kappa) abs(W_+) chi_R H_+^2)_+ . $
Here $H_±=H(±k)$ and similarly for $W$. The first line comes from the shared segment on page 5. The second follows by differentiating the fixed and flowing current rules. In the strip the bare tilt reverses the sign assigned to one contribution to the noise. The reflected filling dominates the positive one, strictly above $kappa$. Subtraction of the two dressing equations and positivity of $K^-$ then give $H_->H_+$ at $k>0$. The effective velocity is increasing, so $abs(W_-)>abs(W_+)$ in the strip. Both differences are positive and the first is strictly larger.

#image("junction.svg",width:100%)
#cap[*Figure 4.* Interval arithmetic on the two positive integrals. Enclosure radii are below 0.00002 in the plotted units before rounding. These are conditional predictions of ballistic theories.]

== A quantum support check

With the left side initially empty, $Q_R(T) <= N_R$ on the chosen number sector. The transfer generator is therefore nonpositive at every positive field. Yet the fixed bare tilt on the physical splice assigns a positive term to $0<k<kappa$ bounded below by $beta+log n_R$ in the logarithm. The negative-rapidity contribution is bounded in magnitude by $P_R=avg(v p(ell_R))_+$. Hence this continuation eventually violates the exact bound. The flowing stationary prescription also ultimately gives a positive current, as shown in dilute.md and junction.md.

In the paired optimization the vacuum enforces zero occupation for $u>0$ on page 5. Thus $q<=0$ and $y<=v$. Emptying the segment $-2k<u<0$ costs $P_R$ and achieves zero transfer. The generator tends to $-P_R$ as $beta$ grows. The quantum bound rules out the unrestricted stationary continuations for this junction. It leaves their small-field validity in the quantum gas open.

#pagebreak()
#strip[06   /   Evidence and scope]
= Testing the prediction

== Benchmarks for a finite bias

At $c slash d=3$ the certified sixth derivatives in units of $d^2$ are $-18.46269$ for the interval and $-18.24034$ for BFT, both within $0.00008$. At $lambda=log 3$ the paired result is $g slash d^2 =-2.5813524$ with certified error below $9 times 10^(-8)$. The BFT excess in the same units has a certified lower bound of $0.0006285$, using the initially frozen sign. Direct numerical integration gives the following comparisons.
#v(2pt)
#set table(stroke:(x,y)=>if y == 0 {(bottom: .6pt+teal)} else {none},inset:(x:6pt,y:4pt))
#align(center)[#table(columns:(1.3fr,1fr,1fr,.95fr),align:(left,right,right,right),
  [*Rapidities to*],[*BFT gap*],[*Fixed gap*],[*Frozen gap*],
  [$32 c$],[0.001054551],[0.001073564],[0.000954365],
  [$64 c$],[0.001054553],[0.001073566],[0.000954366],
  [$96 c$],[0.001054553],[0.001073566],[0.000954366])]
#cap[*Numerical check.* Each column subtracts the paired answer using the same cutoff. Fixed uses the bare tilt from the physical splice. Frozen holds the initial dressed sign fixed. The last refinement also raises the time and quadrature orders. These differences monitor discretization error. The rigorous bounds use separate interval calculations.]

At fixed $gamma=c slash d$ the sixth-cumulant correction is nonzero. Its limits are
$ frac(cal(C),d^2) ∼ cases(
   frac(2,gamma) e^(-8 slash sqrt(gamma)) & gamma ->0^+,
   frac(1024,pi^5) gamma^(-4) log^4 gamma & gamma -> infinity .) $
The weak limit uses the concentration of the velocity response at the edges of the rapidity semicircle. The full slope at fixed nonzero field instead scales as $sqrt(gamma)$ there. The strong limit illustrates why it matters to retain the tail. Although the correction vanishes, the slope itself grows in magnitude as $(4 slash pi)(e^lambda-1)^2 log gamma$ in density units.

A classical check of the stationary comparison uses the gas of equal hard rods. At occupied fraction $1/3$, the exact particle-current generator has a positive fourth derivative, while the BFT flow gives a negative one. The calculation in rods.md follows both signs through the switching interval and reproduces the known microscopic result.#refno[7]

== The microscopic assumption

The periodic-cell Bethe overlaps give the paired rate for the initial spectral probabilities, including the two number parities. An auxiliary process samples these probabilities independently, spreads each cell uniformly and transports its heights. The same answer follows in that process even with the infinite separation limit taken first. The cell length and the number of cells per ballistic length both tend to infinity.

#lead[The remaining question is dynamical.] The replacement of unitary evolution by transport of these initial fluctuations on the boundary time scale has not been proved for the unmeasured gas. The paired and stationary laws are compared as ballistic predictions. No measurement at the initial time is part of the target observable.

== Sources and verification

#block[
#set text(size:10.2pt)
#set par(leading:3.7pt,spacing:3.8pt)
#refno[1] Horváth & Bertini, #link("https://arxiv.org/pdf/2609.09139")[arXiv:2609.09139], Eqs. (50), (60), (68)–(69). \
#refno[2] Horváth, Doyon & Ruggiero, #link("https://doi.org/10.1103/gds2-l18d")[Phys. Rev. Research *8*, 023350 (2026)], §VI B. \
#refno[3] De Nardis et al., #link("https://arxiv.org/pdf/1308.4310")[arXiv:1308.4310], Eqs. (1), (7), (28) and Appendix B. \
#refno[4] Hübner & Doyon, #link("https://arxiv.org/pdf/2406.18322")[arXiv:2406.18322] and #link("https://arxiv.org/pdf/2411.04922")[arXiv:2411.04922]. \
#refno[5] Kethepalli et al., #link("https://scipost.org/10.21468/SciPostPhys.20.4.105/pdf")[SciPost Phys. *20*, 105 (2026)], §3. \
#refno[6] Travaglino et al., #link("https://arxiv.org/pdf/2606.20445")[arXiv:2606.20445], Eqs. (3), (6), (9)–(10) and supplement. \
#refno[7] #link("https://scipost.org/10.21468/SciPostPhys.8.1.007/pdf")[Myers et al., Eq. (24)] and #link("https://arxiv.org/pdf/2610.03180")[Mondal, Mukherjee & Kundu, Eq. (51)].

*Companion files.* NOTES.md indexes the full proofs. The checks directory includes the Arb certificates, direct integration, scaling tests and reproduction instructions.
]
