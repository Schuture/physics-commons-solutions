# 21. A mixed-difference bound for the higher cumulants

**Proved.** For the centered matrix elements in (20.7), with possibly different frequencies, entries and choices of $z,\bar z$ for different factors, we have for $r\ge3$
$$
 \sum_{j_1,\ldots,j_{r-1}}\sup_{\rm momenta}
       |\operatorname{cum}(b_{j_1}^{(1)},\ldots,b_{j_{r-1}}^{(r-1)},b_0^{(r)})|
             \ \le\ (Cr)^{Cr}\kappa^{-5r\varepsilon}.
 \tag{21.1}
$$
This estimate also works for $r=2$, but we will need and prove a **uniform** bound for the Fourier sum of the second cumulant in Section 22. At fixed $\kappa$ the sums converge also with any fixed polynomial weights on the $j$'s and any fixed momentum derivatives. The next argument is on product spaces, allowing the nonsmooth dependence on the auxiliary inputs in Section 14.

## 21.1 Connected terms in a product of independent labels

First take finitely many independent labels. Consider $r$ bounded complex functions $X_i$ of all the labels, $1\le i\le r$. Order partitions of these $r$ indices by refinement, with $0$ the partition into singletons, $1$ the single block. Write
$$
                m(\pi)=(-1)^{|\pi|-1}(|\pi|-1)! .
$$
At each label $l$ use $r$ copies, one for each function. For a partition $\pi$ let $\nu^l_\pi$ be the probability law where copies in each $\pi$-block have the same value and different blocks use independent values with the given label law. From the log definition in Section 16.3,
$$
 \operatorname{cum}(X_1,\ldots,X_r)
       =\sum_{\pi}m(\pi)\int \prod_i X_i\,d\bigotimes_l\nu_\pi^l .
 \tag{21.2}
$$
Here each $X_i$ uses its own copies. Indeed the probability integral is a product of moments, one for each block.

We expand these measures one label at a time. Start with a partition $\tau=0$. At a particular label regard the groups of replicas in the blocks of $\tau$ as single vector variables with joint law $\nu=\nu^l_\pi$. For a nonempty collection $D$ of these groups let $K_D$ be the signed joint cumulant measure on their copies. Explicitly,
$$
             K_D=\sum_{\rho\ {\rm partition\ of}\ D}
                       m(\rho)\bigotimes_{B\in\rho} \nu_{\cup B},
 \tag{21.3}
$$
where $\nu_{\cup B}$ is the marginal of $\nu$ on all the copies in the groups of $B$. The total variation norm is at most $(C|D|)^{C|D|}$, and for a singleton collection the norm is one. If $|D|\ge2$, deleting any single group by taking its marginal away gives the zero signed measure on all remaining groups. This follows by evaluating on rectangles and using that a joint cumulant with one constant variable vanishes, by the log formula. By the inverse moment-cumulant identity,
$$
                  \nu=\sum_{\Lambda\ {\rm partition\ of}\ \tau}
                                   \bigotimes_{D\in\Lambda} K_D .
 \tag{21.4}
$$
Again check on rectangles, which determine finite signed measures. For each term in (21.4) replace $\tau$ for the next label by the coarser partition whose blocks are $\cup D$, $D\in\Lambda$. This defines a history of partitions, ending at $\tau_f$.

For a fixed history, before summing over $\pi$ the product of the signed measures depends only on the restrictions of $\pi$ within the final blocks of $\tau_f$. Indeed every marginal in (21.3) is on copies within a single such block, and the original marginal law depends only on the restriction of $\pi$ to those copies. Thus whenever $\tau_f\ne1$ the history cancels in (21.2). To see this, any function of $\pi\wedge\tau_f$ (the common refinement by intersections) is a linear combination of the indicators $\mathbf1_{\rho\le\pi\wedge\tau_f}$ for $\rho\le\tau_f$, by triangular inversion on the finite set of refinements of $\tau_f$. But $\sum_{\pi\ge\rho}m(\pi)=0$ for $\rho\ne1$, by evaluating the cumulant of $|\rho|$ constants equal to one. No summability or cancellation estimates for this inversion are needed.

## 21.2 Differences on a tree

Consider a surviving history ending at $1$. Call a collection $D$ in (21.4) with at least two groups a merger. The total of $|D|-1$ over all mergers is $r-1$, so the total number of incident groups $\sum |D|$ is at most $2(r-1)$. The total variation costs across all labels are therefore bounded by $(Cr)^{Cr}$, since all unchanged groups use probabilities. There are at most $(Cr)^{Cr}$ histories apart from choices of the actual label indices at merging steps. One encoding orders the at most $r-1$ mergers, marking simultaneous ones, and records their lists of old groups by their smallest original function indices. Once these and the merging labels are fixed every other step is the unique term with no mergers.

For each incident group at a merger of label $l$, the zero-marginal property permits inserting a difference on the product of functions of that group, subtracting its value when all copies of that group's $l$ input are frozen at fixed values. Indeed the removed term is independent of the entire group at this label. These subtractions commute for different group-label pairs, and a term with any one group deleted integrates to zero. Telescope a group subtraction by changing one of its copies at a time. Each resulting term contains a difference in label $l$ on **one chosen function** of the group. The other members of the group use one of the fixed or original copies. Expanding all such telescoping sums gives at most $r^{2(r-1)}$ choices. The absolute value is then bounded by the total variation estimate times a product, over $i$, of mixed difference suprema of $X_i$ in the chosen labels incident to it. At a given label any one function belongs to only one old group and hence occurs in at most one such difference there. Repeated incidence at later steps uses distinct labels. All operations involve independent coordinates of the replica arrays before they are integrated, so differences on one function commute even if their groups were nested at different steps.

Draw a bipartite graph with one node per original function and one extra node for each merger, the latter connected to the chosen representative of each of the old groups it joins. This graph is a tree. Initially the connected components are the singleton functions. Each merger joins distinct components by one new node with one incident edge in each, so it creates no cycle. At the end there is a single component. Simultaneous mergers join disjoint components. The sum over $\pi$ in (21.2) (including its coefficients), histories and representatives apart from the actual label choices still costs at most $(Cr)^{Cr}$.

## 21.3 Summing spatial positions

Use $X_i=b_{j_i}^{(i)}$ and root the tree at the last function with $j_r=0$. Each function of tree degree $s_i$ has the deterministic mixed-difference envelope of (20.8), depending only on the $s_i$ label positions relative to its anchor and their types, by translation covariance. Use the envelope on all distinct lists and extend by zero on lists with repeated label indices. As all summands are now nonnegative upper bounds, forget ordering constraints on the merger labels and allow disjoint simultaneous mergers to sum their indices independently. The original assignments are included.

At fixed types of the merger labels, specifying the relative index of the incident label to the anchor on each edge is equivalent to specifying every function anchor except the root and every merger site. This is just solving differences along the rooted tree in $\mathbb Z^d$. The resulting sums of envelopes therefore factor over function nodes. There are at most $C^r$ assignments of the finitely many types, and each fixed-type sum is bounded by the unrestricted sum in (20.8). Since $\sum_i s_i\le2(r-1)$, the product is bounded by
$$
              (Cr)^{Cr}\kappa^{-\varepsilon\sum_i(2s_i+1)}
                    \le (Cr)^{Cr}\kappa^{-5r\varepsilon}.
$$
This proves (21.1) for finitely many active labels, with the full-space envelopes even if the set of active labels is not shift invariant. For the infinite set, freeze all but a growing finite cube. The variables converge by Section 20.3, so the same inequality passes to the limit by first taking finitely many terms of the nonnegative sum. Uniformity over frequencies follows from the envelopes. The version at fixed $\kappa$ with weights follows since every absolute anchor position is bounded by a sum of relative edge distances along the tree. Apply the same proof to any derivatives of the individual factors, with the finite-moment bounds of Section 20.3. This completes the cumulant estimate.

**Numerical.** [The replica checks](../data/check_cumulants.txt) expand the signed measures on all partitions up to five replicas for small biased Bernoulli laws, checking the moments, zero marginals, vanishing of the disconnected sum and agreement of the final connected sum with the original cumulant.
