# Separating pair memory from the stationary approximation

**Status.** Proved for the transfer problems defined below. This gives two sign reversals in a neighborhood of zero bias. The result sharpens (39) by treating either ordering of the two fields and by making separate comparisons with the unpaired optimization, BFT and the fixed tilt. In particular the stationary comparison alone cannot be interpreted as the size of pair memory.

## 1. A common comparison

Fix \(c,d>0\) and use the density step \(d,d e^\eta\). At transfer tilt \(\beta\), let
* \(G={\cal G}(\beta|\eta)\) be the paired optimization (34),
* \(U\) be the stationary variational value (U1) using the **same zero-ray splice as BFT**, now at preparation bias \(\eta\) and transfer tilt \(\beta\),
* \(F_{\rm B}\) be (22) with the same independent fields,
* \(F_{\rm J}\) be (33) with that splice and transfer tilt, and
* \(F_c\) be the central row of (35), bare sign in both positions.

These are comparisons of Euler functionals at specified inputs. The experimental interpretation of the transfer weight with number-sharp reservoirs is [given separately](junction.md). Only \(G\) on \(\beta=\eta\) is used for the principal interval answer. Write \(\epsilon=|\eta|+|\beta|\). To error \(O(\epsilon^7)\) in each line,
\[
 \boxed{\begin{aligned}
 G-U &=\tfrac{{\cal C}}{12}\beta^2
    (\eta^4-16\beta\eta^3+14\beta^2\eta^2-6\beta^3\eta+\beta^4),\\
 U-F_{\rm B} &=\tfrac{{\cal C}}{60}\beta^4
    (15\eta^2-14\beta\eta+4\beta^2),\\
 U-F_{\rm J} &=\tfrac{{\cal C}}{12}\beta^2(\eta-\beta)^4 .
 \end{aligned}}                                                        \tag{X1}
\]
In particular (39) holds in **all** directions. For the interval, in units of \({\cal C}\) the sixth derivative of \(G-U\) on the diagonal is \(-360\), and of \(U-F_{\rm B}\) is \(+60\). Their sum is \(-300\). For comparison, with equal reservoir densities fixed and a transfer tilt only (\(\eta=0\)), the sixth derivative of \(G-F_{\rm B}\) is **positive**, \(108{\cal C}\). In this latter case \(G>U>F_{\rm B}>F_{\rm J}\) at sufficiently small nonzero fields. With equal densities there is no shifted interface zero in the untilted partitioning problem. The strip appears during biasing.

## 2. Proof of the expansion

It suffices to take \(\beta>0\), using reflection to get the other sign (\(d\) changes by a factor \(1+O(\epsilon)\), giving only a seventh-order error). Use the unbiased constants of (23) and put
\(r=\eta-\beta,\ k=b_* x,\ P_r(y)=y^4/4-r y^3/3\).
In particular \(x\) here is a signed rescaled rapidity of order \(\epsilon\). Write \(D_y(x)={\bf1}_{x<y}-{\bf1}_{x<0}\), so
\[
 \int_{\mathbb R} x^2(x-r)D_y(x)\,dx=P_r(y)
\]
for either sign of \(y\).

The argument (40)–(41) applies verbatim with errors measured by \(\epsilon\). To be explicit, both log-odds mismatch coefficients on the signed segment have the leading values \(d_-=2\chi h^2\beta r,\ d_+=-2\chi h^2\beta r\), up to \(O(\chi\epsilon^3)\). In (41), \(y_+(k)=M(k-b_* r)+O(\epsilon^2)\) and \(y_-(k)=M(-k-b_* r)+O(\epsilon^2)\) on the strip. The entropy and Lipschitz estimates following (41) used only absolute bounds and still put the error from reoptimization at \(O(\epsilon^{10})\). For \(r\ge0\) integrate the negative part of the first displacement, for \(r\le0\) the positive part of the second. More precisely the Lipschitz property of the positive and negative parts bounds the error by \(O(\epsilon^7)\) even at \(r=0\). Since \(\int_0^{|r|}x^2(|r|-x)dx=|r|^4/12\),
\[
 G-F_c=-{\cal C}\beta r^5/6+O(\epsilon^7).                             \tag{X2}
\]

For \(F_{\rm B}\) the initial and moving sign zeros are \(b_*\eta+O(\epsilon^2)\) and \(b_*(\eta-u)+O(\epsilon^2)\) at field \(u\), by the proof of (26). In (27) at field \(t\in[0,\beta]\) the mismatch relative to the central prescription at the same integrated charge has leading value
\[
 2H_0\left[\eta D_\eta(x)-\int_0^t D_{\eta-u}(x)\,du\right] .
\]
Indeed this counts the initial mismatch and integrates the subsequent change in sign, even when the zero passes through the origin. For \(F_{\rm J}\) omit the integral. The error of this expression integrated in absolute value over \(x\) is \(O(\epsilon^3)\) uniformly in \(t\). The shifts of the indicator endpoints are \(O(\epsilon^2)\) and their amplitudes are multiplied by a field or a field interval. All other errors are \(O(\epsilon^2)\) on a strip of width \(O(\epsilon)\). The logistic conversion multiplies by \(\chi(1+O(\epsilon))\), and the transposed weight equals \(Mb_*(x-r)+O(\epsilon^2)\) by (41) and (28). The error in the final integral is therefore \(O(\epsilon^7)\). The resulting comparisons are
\[
 \begin{aligned}
 F_{\rm J}-F_c&=2{\cal C}\beta\eta P_r(\eta)+O(\epsilon^7),\\
 F_{\rm B}-F_{\rm J}
   &=-2{\cal C}\int_0^\beta(\beta-u)P_r(\eta-u)\,du+O(\epsilon^7).
 \end{aligned}                                                         \tag{X3}
\]

Finally compare any sign in (U1) with \(F_{\rm J}\), using the proof of (U2). The secant against the sign \(S=\operatorname{sgn}k\) differs from the final fixed-tilt filling by \(O(\epsilon^2\chi)\) uniformly since every integrated charge equals \(\beta h+O(\epsilon^2)\). Thus its transposed weight on the strip is again \(Mb_*(x-r)+O(\epsilon^2)\) and has sign \(S\) outside an \(O(\epsilon)\) strip. The pressure bracket is \(\beta^2 h^2\chi+O(\epsilon^3\chi)\). Keep only positive gain for the upper bound and switch on the interval between 0 and \(b_*r\) for the lower. Both give the last line of (X1) by the integral in (X2). Combining with (X2)–(X3) yields the other two lines by expansion. One can check the second line by using
\(P_r(r+s)=-r^4/12+r^2s^2/2+2rs^3/3+s^4/4\).

## 3. Two sign reversals

For each comparison \(G-V\) in the table, fix sufficiently small \(\eta>0\) and increase \(\beta>0\) in a sufficiently small fixed neighborhood of zero. There are exactly two zeros there. They have \(\beta/\eta=t_i+O(\eta)\) with \(t_1,t_2\) the positive roots of the displayed polynomial. The sign starts positive, becomes negative between the two zeros and then positive again. Each interval in the table has rational endpoints.

| \(V\) | Leading polynomial in \(t=\beta/\eta\) up to a positive factor | First root | Second root |
|:--|:--|--:|--:|
| \(U\) | \(t^4-6t^3+14t^2-16t+1\) | \((0.066,0.067)\) | \((3.126,3.127)\) |
| \(F_{\rm B}\) | \(9t^4-44t^3+85t^2-80t+5\) | \((0.067,0.068)\) | \((2.496,2.497)\) |
| \(F_{\rm J}\) | \(t^4-5t^3+10t^2-10t+1\) | \((0.111,0.112)\) | \((2.560,2.561)\) |

Each polynomial is strictly convex by its quadratic second derivative, positive at 0 and negative at 1. Substitution at the interval endpoints gives opposite signs. The polynomials follow directly from (X1) by dividing by \({\cal C}\beta^2\eta^4\) and multiplying the rows by \(12,60,6\) respectively.

Here are the regularity details needed to exclude extra small zeros. On the first quadrant the branches have analytic extensions in \((\beta,\eta)\) at zero, separately for the two sides of \(\beta=\eta\).
* For \(G\), use (B4). At the origin \(Y_q=w\) since all pressure derivatives equal the diagonal \(n\) there. The cutoff derivative of \(Y_q(q)\) at zero is \(M>0\) on either side. For a maximizing or minimizing cutoff the corresponding trial velocity is \(w+O(\epsilon)\) uniformly by the bounded shifts and envelopes, so every such cutoff tends to zero. Apply the analytic implicit function theorem on the two sides exactly as for (B1), with both fields as variables.
* For \(F_{\rm B}\) use §5 of [stationary.md](stationary.md) keeping \(\eta\) in the initial splice and \(\beta\) in the flow. The tails are parametrized in the orientation for positive \(\beta\). Motion of the zero is strictly decreasing even if it passes through the origin, and the strip integrals need no split at the bare zero. For \(F_{\rm J}\) the initial splice stays positive at \(\eta>0\), and it suffices to split at that splice and zero.
* For \(U\) the cutoff \(q\) is the final velocity zero by (U1) and hence \(O(\epsilon)\). It is strictly below the initial splice \(\kappa_0\) for small \(\beta>0\) uniformly in small \(\eta\). Indeed the final shift is \(\beta h\,\operatorname{sgn}(k-q)+O(\beta\epsilon)\) and its velocity numerator at \(\kappa_0\) is \(\Gamma\beta+O(\beta\epsilon)\), by dressing, replacing the sign by \(S\) at a cost \(O(\beta\epsilon)\) under the kernel. Thus the integrals split at \(q,\kappa_0\) in this order. The sign-fixed equations on those three pieces and the final-zero condition have analytic continuation near the origin by the short contour argument of (D2). The bare sign at 0 is unnecessary. At zero field the charges vanish, the final velocity numerator is \(w\) independently of \(q\), and the derivative of its value at \(q\) is \(M\). The implicit function theorem gives the required analytic branch. In particular this justifies ordinary one-sided Taylor expansions also in (U6), and reflection matches their first difference at order 22.

The real uniform \(O(\epsilon^7)\) errors in (X1) on each open sector force all terms through degree six of these analytic branches to be as stated. Thus on compact \(t\)-intervals away from zero the rescaled comparisons converge with first derivatives to the indicated polynomials times their positive factors. For \(t\) near zero the low-\(\beta\) branch is exactly divisible by \(\beta^2\), since all four generators vanish at zero and have the same mean for every \(\eta>0\), by (36), (22), (33) and (U1). For the latter the first derivative follows uniformly in the sign from \(a_\sigma=\beta h_{m_0}+O(\beta^2)\). Division preserves an \(O(\epsilon^5)\) remainder and excludes roots approaching \(t=0\). For \(t\to\infty\) the leading coefficient in units of \(\beta^6\) is strictly positive and the error is \(O(\beta)\). The two simple roots away from zero and the diagonal therefore each give exactly one analytic crossing in the scaled variable. The bounds near zero and infinity and compactness elsewhere finish the proof.
