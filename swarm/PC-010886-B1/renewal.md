# Marking a patch to obtain a common part of a renewal kernel

**Proved.** Continue with $\mathcal S,X_s,a_s,N$ of [receding.md](receding.md). We construct the kernel used for [the particle pole](pole.md). The point of the construction is to retain a common contribution **in the same equation for every incoming graph**, with control of any negative coefficients. A switch at one deterministic site has too small a weight. An independent mark at every site with a suitable small probability restores the correct scale, and the misses can be continued on graphs with more deletions.

Here $L$ is a large integer and $K=2L$. Choose a fixed small $\delta>0$ and put $b=\delta/L$. All the absolute constants in the next statements can be taken independent of these choices, for small enough $\delta$, then large enough $L$ depending on $\delta$. The notation $C_L$ instead allows dependence on both. The renewal equation is
\[
 X_s(j,u)=E_s(j,u)+
       \sum_{k\ge K}\sum_{v,r}
     [A_s(k,v,r)+B(k,v,r)]X_r(j-k,u-v).                               \tag{V7}
\]
It holds for all integer $j\ge0$, with the earlier convention of zero below $N$. Kernel $A_s$ here is signed, with negative part $A_s^-$. The earlier scalar $A$ without subscript remains $g_R$. The properties we require are as follows.
\[
\begin{aligned}
 B&\ge0,\qquad \operatorname{supp}B\subset\{k=K\},\qquad
                  c b\le\sum B\le C b,\\
 \sup_s\sum A_s^- &\le C\delta b+C e^{-cL},\qquad
 \sup_s\sum |A_s|\le C,\qquad
 \sup_s\sum_{v,r}|A_s(k,v,r)|\le C e^{-ck}\quad(k>K).
\end{aligned}                                                         \tag{V8}
\]
The term $B$ is independent of $s$ and is the convolution in $v$ of a nonnegative kernel with the uniform probability on the integer square of radius $\lfloor\sqrt L R\rfloor$ about zero. For some $\alpha>0$ we have
\[
 \begin{split}
 \sup_s\sum_{j,u} |E_s(j,u)|e^{\alpha(j+|u|/R)}&\le C_L,\\
 \sup_s\sum_{k,v,r} (|A_s(k,v,r)|+B(k,v,r))
                               e^{\alpha(k+|v|/R)}&\le C_L. 
 \end{split}                                                         \tag{V9}
\]
All kernels act by ordinary sums over the countable state and integer displacement. A coefficient's mass means its sum over those variables.

## V4. An exact first-mark formula

For a set of selected sites $M$ in a graph $J$, take two vacua, and let $D(U)$ be the union of the components touching $U\subset M$ in this sample. For the two currents with sources $xy,\varnothing$, the mass with marked component missing $U$ is
\[
               \mathbb E G_{J-D(U)}(x,y).                              \tag{V10}
\]
Here and below keep zero rows at deleted sites. This follows by exposing the clusters of $U$ first and replacing one vacuum off them by the current with sources. Order the eligible sites deterministically. For $z\in M$ put $D_z=D(\{w\in M:w<z\})$. Then
\[
 G_J(x,y)=
 \mathbb E G_{J-D(M)}(x,y)+
   \sum_{z\in M}\mathbb E\big[
                  G_{J-D_z}(x,z)G_{J-D_z}(z,y)\big].                    \tag{V11}
\]
Indeed the sum counts the first selected site of the marked component. Apply (V10) to the earlier misses retaining the visit to $z$ in the complement, and (F1) there. It also follows by subtracting successive versions of (V10). All expectations in this formula are over vacua with **no dependence on $y$**. In particular
\[
 G_J(x,z)-\mathbb E G_{J-D(U)}(x,z)
           \le\sum_{w\in U}G_J(x,w)G_J(w,z).                           \tag{V12}
\]
These identities hold in infinite volume for finite selections by the exhaustion argument after (BR4) or (F7), using tightness of the finitely many revealed components. We use them below with a random selection independent of the vacua.

## V5. The patch and its weight

Choose $v_0$ uniformly in the square in (V8). Let $P$ be the sites on the plane at $LR$ within transverse max distance $R$ of $v_0$. Use lexicographic order within $P$. Select the sites independently with probability
\[
                     \vartheta=\delta/(R^2 A).
\]
It is less than one near criticality by (A1+). Write $F$ for the full graph. Uniformly in $s$, for $z\in P$,
\[
       c A/L\le \frac{e^{\mu LR}}{a_s}G_s(0,z)\le C A/L .               \tag{V13}
\]
The upper bound is (U1), (U9). For the lower use (U5) with an intermediate point $z_0=M R e_1$, $M$ a sufficiently large **fixed** integer, and require $L\ge 2M+10$. The full pair from $z_0$ to $z$ is bounded below by $c A e^{-\mu (L-M)R}/L$ by (U21), with $c$ independent of $M$. The loss in this pair is at most
\[
 \frac C{R^2 A}\sum_v G(MR,v)G(LR,z_\perp-v)
                 \le C A e^{-\mu (L+M)R}/L
\]
by the pointwise plane deletion calculation in U2, (W2) and (U9). Choose $M$ large to make this at most half. The first part of (U5) gives the claim with a fixed constant.

Write $\mathbb E_s$ for expectation over the two vacua in $s$ and over the independent selection and square. For each $z$ conditional on its selection and on $v_0$,
\[
 0\le \mathbb E_s[G_s(0,z)-G_{s-D_z}(0,z)\mid v_0,z\in M]
       \le C\delta \,a_s e^{-\mu LR} A/L.                             \tag{V14}
\]
Indeed apply (V12), (V13) and $\vartheta H(0)\le C\delta$ to the earlier sites. The sum of the coefficients of second rows in (V11) after including $e^{\mu LR}/a_s$ is at most $C\vartheta |P| A/L\le C b$. This calculation also bounds the cost of (V14) on the coefficient scale by $C\delta b$.

We call a deletion $D_z$ or $D(M)$ good when it lies entirely in the box of radius $\lfloor LR/4\rfloor$ about $(LR,v_0)$. For either graph $s$ or $F$, uniformly given any selection and square, failure has probability $\le Ce^{-cL}$. More generally the probability of extending to distance $aR$ from this centre for $a\ge8$ is bounded by $Ce^{-ca}$. The patch meets a bounded number of $R$-cells. Apply the **existence** bound of (DC6) for two vacua to each. It holds also on $s$ since the conditional crossing upper bound in (DC5) can only improve on increasing to the full wired comparison graph, and the counting argument of DC2 is unchanged. This avoids a union bound over microscopic sites.

The laws of any particular good $D_z$ in $s$ and $F$, conditional on any fixed selection and square, have a ratio between $e^{-C e^{-cL}}$ and $e^{C e^{-cL}}$ whenever either has positive probability. In fact for a specified set $D$, the internal connected-component weights agree since the two graphs coincide there. The remaining factor is $(Z_{s-D}/Z_s)^2$ or its analogue in $F$, with partition sums on fair references. Each single ratio is the expectation of the positive function that cancels all interactions incident to $D$. Its support is in the good box enlarged by one. Changing the bonds of $s$ back reweights the spins behind the original plane by a positive function. Apply the log cross-ratio estimate in [U3](bias.md), covering the enlarged box by $O(L^3)$ cubes of radius $R$. The polynomial factor is absorbed in the exponential. The argument holds with finite free boxes first and then by passage to the limit. It is immaterial how many bonds make up the original deletion. The same proof works for $D(M)$.

## V6. Projecting the rows

In (V11) use $J=s,x=0,y=(jR,u)$, with the specified random selection. For the miss term use (V2) at delay
\[
 k(D)=\max\left(K,\ 1+\left\lceil\frac{\max_{w\in D}w_1}{R}\right\rceil\right)
\]
and take $K$ for an empty set. Every deleted edge now lies behind or up to the cut. When $j<k(D)+N$ instead put this term in $E_s$. The mass bound in (V3) is uniform in $D$. The delay above $K$ costs $C e^{-ck}$ by the extension estimate, so (V3) also gives the required displacement weights. The tail assigned to $E_s$ for $j\ge K+N$ is exponentially small in $j$ in the same way, since the row itself is bounded by the corresponding $X_s$, apart from the selection probability. For bounded $j\le K+N$ use (V1).

For a summand with $z\in M$ first take out the coefficient
\[
                       w_s(z,D_z)=
               (e^{\mu LR}/a_s)G_{s-D_z}(0,z)                           \tag{V15}
\]
inside the expectation. Its remaining row from $z$ is normalized by $e^{\mu(j-L)R}/H(0)$, with denominator 1 instead of $a_s$ in (V2). For bad $D_z$ proceed as for the misses, with delay $k(D_z)-L$ relative to $z$, and translate the displacements by $z_\perp$. Use (V13) for a uniform upper bound on (V15) and sum over selected sites, with total coefficient $\le C b$. The exponential-tail estimates were conditional on the selection. Also $|z_\perp|\le C\sqrt L R$ and $k-L\ge k/2$. As before the error estimates here are needed only for $j\ge K+N$. One can simply set $E_s=X_s$ at smaller $j$.

On good $D_z$ replace the remaining row in $s-D_z$ by that in $F-D_z$. For the **difference**, with negative sign, apply (V5) to the two graphs based at $z$, with $l=L$. The old deletions have both endpoints at axial coordinate $\le-LR$ relative to $z$. The common deletion at $D_z$ is entirely behind the new forward cut at distance $LR$ from $z$. This contributes signed coefficients to $A_s$ of total absolute mass $\le C e^{-cL}$, and for each $k>K$ mass $\le C e^{-ck}$. The error and displacement bounds follow from (V5), with the shifts in time and position just described. Thus we have made the replacement in an **exact** equation, without accumulating a fixed error in each new application.

For good $D_z$ project the new full-graph row with this deletion by (V2) at delay $L$ relative to $z$, hence $K$ in total. These coefficients are nonnegative and their total is bounded by (V3) with initial denominator 1. This proves the bounds required before extracting the common term. In particular for fixed $L$ the terms at delay $K$ have uniformly bounded exponential displacement moment. At greater delays use (V3) with sufficiently small $\alpha$ against the exponential cost of the delay, and (V5) for the signed part. The remaining estimates of (V9) follow as well.

## V7. Extracting the common term

In the good projected terms of the last paragraph replace the law of $D_z$ by the law in $F$ and replace (V15) by $c_0 A/L$, where $c_0>0$ is smaller than the lower constant in (V13). Keep the choice of $v_0$, the selection and the good condition. Call the result $B$. Put the exact difference, original projected terms minus $B$, into $A_s$. Its negative mass is bounded by $C\delta b+C e^{-cL}$. Indeed before projection, replacing (V15) by the undeleted coefficient of (V13) increases the measure by mass at most $C\delta b$ by (V14), even upon restriction to good sets. Replacing the vacuum probabilities on these sets costs at most $C e^{-cL}$ by their relative bound, using (V13). Reducing the resulting undeleted coefficient to $c_0 A/L$ can only decrease the measure. Projection is positive with bounded mass norm. This proves the negative-part estimate. All other terms in $A_s$ were positive except for the controlled terms from (V5).

The choice of the uniform translate $v_0$ gives the exact convolution assertion. After translating back to the centre of the patch the good condition, ordering, vacuum law and graph for the projection in $B$ do not depend on it. Use translation-invariant edge orders for the paths, for instance by coordinate and sign.

It remains to give a lower bound for the mass of $B$. Use the projected rows at $j=K+N$ and sum over the terminal plane. Before projection, for fixed $v_0,z\in P$ given $z\in M$, the expected total of the row from $z$ in the full graph with $D_z$ deleted is at least
\[
                   (1-\vartheta H(0))H((j-L)R).
\]
Use (V12) with first point $z$, second point the terminal, and sum that terminal. Each earlier site is in the same plane as $z$. Dropping bad sets costs at most $C e^{-cL}H((j-L)R)$ by Griffiths. Thus the normalized mass is at least a fixed positive constant by (W2) for small $\delta$, large $L$. Each projected state has bounded plane mass by (V1). It follows that $\sum B\ge c\vartheta |P| A/L\ge c' b$. The upper bound follows from (V3). This proves (V7)–(V9).

**Computer-assisted (certified for finite cases).** [marks.py](tests/marks.py) and its [output](tests/marks.txt) check (V10) on every subset of a layer, the switching and first-order correction estimates after independent thinning, and the common-part accounting. The calculation uses both connected masses and an independent exposure of vacuum components. [behind.py](tests/behind.py) tests the signs used when replacing a graph. These checks do not control the uniform constants.
