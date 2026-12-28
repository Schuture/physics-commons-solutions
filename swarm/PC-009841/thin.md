# The limit of unbounded scale separation

**Proved analytically.** We verify (2) of [scalar.md](scalar.md) strictly for $K=1$ and
\[
             0<H=a/q\le2^{-68}.
\]
Use the notation of that file, including the positive multiplier (3). In this part of the proof no conditional addition is needed. All estimates are uniform up to spin $v=1$.

## 1. Separating the two small quantities

Put $L_H=2+\log(1/H)$. We have $H L_H<2\cdot10^{-19}$, by monotonicity and $\log 2<0.7$. Here
\[
  M=\langle\zeta\rangle,\qquad
  1-H L_H\le M\le1+q/2+q^2/6,\qquad
  q/2\le X\le 2q+H L_H .
\]
For the lower bound on $M$ use $\zeta\ge Y/(H+Y)$ since $I\le a+T$. Split at $H$ and one. The other bound is from Section 5 of scalar.md. Now use $X=1-teM$. Also $0\le w\le (X/B)^2$ by (1) of weak.md, and $1-w=t^2 e W$.

We record loose bounds with the constants used below. From (4)–(5) of scalar.md,
\[
\begin{gathered}
 .99<W<3.4,\quad |R|<4,\quad 0\le c_\pm\le W/2,\qquad
        0\le G_t,G_m\le1/B<1.01,\quad 0\le g_+<2a,\\
 .12 e<U_1<4,\qquad |N-1|+|Y_c-1|\le 40a,\quad
 |j-1|\le 50a,\qquad
            |J|\le 3,\quad |2J+U_1|\le 300 a (e+U_1).
\end{gathered}                                                     \tag{1}
\]
Indeed $t/2\le F\le1$ and $1-HL_H\le M\le 5/3$ in (4). Each squared denominator sum in $c_\pm$ is at least $1-w$ and at most eight. The minus denominator is at least $1-wv$ and, for the lower bound on $U_1$, the plus denominator is at most eight, the minus at most four. Thus their sum is at least $3t^2 e W^2/16$. Use $c_++c_-\le W$ for the upper bound. For the last estimate $2C_0=c_++c_-+Pv(c_--c_+)$ in (5), $P\le 2a$, and $|R|\le 4$. To see the $e$ in the $PR$ contribution use $R= W/2-Z/B=(H_0 F-Z B)/B^2$, $Z=M$, $H+t=1+H e$ and $1-F,1-B\le 2e$. These estimates in particular give $J<0$.

It follows that $|t_j+e U_1|\le 2\cdot10^3 a$ and
\[
               C_q\le -U_1/3+10^4 H .                            \tag{2}
\]
Indeed use (15) of scalar.md and $L_1(-ate v^2 U_1)=1+O(10a)$ where the difference is at most $10a$. When $q\le .99$ this gives $C_q\le-0.00039$, and when $q\le10^{-4}$ it gives $C_q\le-0.03$. For $q>.99$ keep also the last term of (9) of scalar.md, at most $-0.2$ by $w>.96,\ X\ge q/2$, and use $C_q\le 10^4 H$.

A crude integral estimate that suffices for $q\ge 10^{-4}$ is
\[
  |t_j+A_1|\le10^6(1+T)^2\exp(T/10),\qquad
 \left\langle m_0(1+T)^2\exp(T/10)\right\rangle\le100 H L_H.       \tag{3}
\]
For the first, $\zeta\le 1+T,\ \zeta E\le1,\ m_0\le1$, $|E_p|\le 2$, $|L_d|<2$, $|Z_h|,|X_j|,|t_1|\le 20$ and $|L_b|,|K_b|\le 30(1+T)$ in (7). Use $\phi_2(z)\le\frac12\exp(\max(0,z))$ for real arguments and $a\le 2^{-68}$. For the second estimate split at $Y=H$ and at one with $m_0\le\min(1,H(1+T)/Y)$. Beyond one integrate the polynomial against $\exp(-0.9Y)$. By (2)–(3) and $C_m\le t_j+A_1$ this proves strictness for $q\ge 10^{-4}$.

## 2. The one-site comparison

Suppose now $q<10^{-4}$. We use the elementary log inequality $\log(1+b)\le b-b^2/2+b^3/3$ for all $b>-1$, obtained by differentiating the difference on each side of zero. This permits the upper bound
\[
 C_m\le\widehat C=t_j+A_1-D t^2 E C^2(1/2-b_0/3).
\]
We first evaluate its reference value $\widehat C_0$ at fixed $v$ and $m_0=m\in[0,1]$. Take $q=a=T=w=P=0,\ t=e=B=W=D=1,\ \zeta=1-m$, with the continuous versions of (5) and (7), so $G_t=1/2-vc_+$, $G_m=1/2+vc_-$, $j=N=Y_c=1$, $J=-(c_++c_-)/2$. Here $m$ is just a scalar. We claim
\[
                 \widehat C_0(m,v)\le -0.06\,m(1-m).             \tag{4}
\]
Let $b=\sqrt{1+v}-1$. In this limit $S=2b m(1-m)$ and $f_0$ of (6) becomes
\[
             f=m^2+2m(1+b)(1-m)(1-bm)^2+(1-m)^2(1-bm)^4.
\]
Indeed this follows by substitution in (7)–(8) with $f_0=1+b_0$. Another derivation takes a sequence $T/u\to(1-m)/m$, $a\to0$, $w,P\to0$, first for $0<m<1$. By (8) of opposite.md the one-site state tends to the displacement by $-\sqrt{m(1-m)}$ of $\sqrt m\,|1\rangle+\sqrt{1-m}\,|0\rangle$, with uniform exponential moments. The color matrix has eigenvalues $\sqrt{1\pm v}$. In its coherent kernel displace both colors. This extracts $\exp(2b m(1-m))$ and replaces the vacuum coefficient by $\sqrt{1-m}(1-bm)$. The one-particle term is along the plus eigenvector and the $|1,1\rangle$ matrix element is $[(1+v)+(1-v)]/2=1$. This gives the formula. The reference substitutions arise, for example, by taking $q$ and $a/q$ to zero and choosing the site $T$ as just described. Equivalently one can take independent scalar trials with $w,P$ tending to zero as in (4)–(5).

Since $A=m(t_j+A_1)$ in this limit, (7) yields
\[
 \widehat C_0=\frac{f-1+2bm(1-m)-(f-1)^2/2+(f-1)^3/3}{m^2v^2}.
\]
Write $f-1=-bm(1-m)A_*$, with
\[
 A_*=2+2bm(2m-1)(1-bm)-b^3m^3(1-m)\ \ge 2(1-bm).
\]
The inequality uses $2b^2m^2\ge b^3m^3(1-m)$. The cubic in $f-1$ is nonpositive. Using the lower bound on $A_*^2$ gives
\[
 2-A_*-\tfrac12 b m(1-m)A_*^2
 \le -b m^2[2(1-bm)(1-b(1-m))-b^2m(1-m)]\le -0.4 b m^2 .
\]
Here $b\le1/2$ and $b/v\ge 0.4$. This proves (4), including the endpoints by continuity.



## 3. Uniform error through the corner

For $T\le1$, with $\theta=q+T+w$, we use
\[
       C_m\le -0.06m_0(1-m_0)+10^{12}\theta .                   \tag{5}
\]
Here are details with considerable slack. If $\theta\ge10^{-7}$, drop the log correction as in (3). For $T\le1$ the bound on $|t_j+A_1|$ there can use $10^4$ by $\zeta\le2,\ \zeta E\le1,\ |L_b|,|K_b|\le 15$, and the other bounds in its proof. This proves (5) in that case.

Otherwise compare directly at the same $m_0$ with Section 2. For clarity the following are bounds on absolute differences from those reference expressions, divided by $\theta$. Only arithmetic on the formulas of scalar.md is needed. Use $|1-\exp(-T)|\le T$, $|\zeta-(1-m_0)|\le 3(a+T)$ by $\zeta=(1-m_0)/(t\phi_1(-T))$, and $|1-W|\le 5\theta$ by $W=(1-w)/(t^2e)$. Then one may use the bounds
\[
\begin{array}{c|r}
 \text{quantities} &\text{difference divided by }\theta\\ \hline
 c_\pm &20\\
 G_t,G_m,g,E_p,L_d & 60\\
 U_1,J,t_j,t_1,Z_h,X_j & 2000\\
 L_b,K_b & 3000\\
 A_1,A & 10^6\\
 C,b_0 & 3\cdot10^6
\end{array}
\]
For example the denominator sum for $c_\pm$ is at least $\sqrt{1-w}$ and changes by at most $w$ since only the second root changes. Use $|P|\le 2a,\ |1-B|\le a$, $a=Hq$, and (1) throughout. For $G_t,G_m$ use the forms with $1/B$ in (5) of scalar.md. In the third row $t_1$ is a difference of quadratic terms with factors of magnitude at most $1.01$ and $Y_c$ differs from one by at most $40a$. For $U_1,J$ one can first use $50\theta$ and $30\theta$ respectively by (1). In the fourth row $J$ occurs multiplied by $T$, and $|L|,|K'|\le15a$ so $|\phi_2(L)-1/2|,|\phi_2(K')-1/2|\le15a$. In $A_1$ the term with $2\zeta E_p$ has bracket difference at most $2\cdot10^4\theta$ by the third row, and each square of $L_b,K_b$ changes by at most $9\cdot10^4\theta$. This gives the fifth row. In the final row use $|C_{\rm ref}|=|(f-1)/(m v)|\le3$ from the expression for $A_*$. These bounds give $|\widehat C-\widehat C_0|\le 10^{12}\theta$, proving (5).

We have $w\le 8q^2+6(H L_H)^2$. Using (3), the positive error in (5) integrates after multiplication by $m_0$ to at most
\[
             10^{14} H L_H \big(3q+6(H L_H)^2\big).
\]
Here for the $T$ term use $T=qY$ and $m_0 Y\le H(1+T)$. For $T>1$ the upper error is at most $10^9 H q$ after integration, by (3) and $m_0\le H(1+T)/Y \le H q (1+T)$ on this tail. For the negative term of (5), $Y$ between $H$ and $2H$ has measure at least $0.99H$ and $1/3\le m_0\le0.51$ there. This contributes at most $-0.003H$. Thus (15) is bounded above by
\[
 -0.03q-0.003H+10^{14} H L_H\big(3q+6(H L_H)^2\big)+10^9 H q<0 .
\]
For the last inequality $H^2 L_H^3$ is increasing in $H$ on the indicated range and can be evaluated at $2^{-68}$. This completes the proof.

