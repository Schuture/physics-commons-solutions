# Exact digital commands with certified downstream measurements

**Status. Proof and computer-assisted instances.** The [analog construction](compact.md) imposes the individual poles and proportionality constants exactly on a compact optical command. Here we go one step closer to a device. We give **explicit binary IQ words**, including their spacing and interpolation, and verify the downstream measurements even for a whole ball of fields. The individual poles can move. We bound that motion along with the relative errors of all the proportionality constants. Hard counts in the specified local bands remain **exactly the same**. The intensity and spectral measurements refer to full-line fNLS, including radiation. The precision requirements below are sufficient conditions, with no claim of optimality or laboratory resolution at these rates.

The main difficulty in doing this even for very small errors is the size of intermediate quantities. Unnormalized end-to-end propagation matrices can have exponentially large norm. Evaluating the discrepancy of two normings at an external end and substituting a nearby spectral parameter can have similarly large error. Two devices avoid these losses here. First, reduce growth to the running squared norm of one half-line solution. Second, use the pole residues of the **ratio of two inner matrices** at the observation cuts. The latter estimates depend on where the perturbed pole contributes to the measurement.

## 1. From the commanded field to the discrete data

Use a verified analog pair as in [compact.md](compact.md). For each arm write \(q_*\) for the ideal compact command there, \(q_0\) for its specified dyadic center, and \(p\) for any measured or transmitted field supported on the same record of length \(W\). Throughout the record assume
\[
                   |q_*-q_0|\le \rho,\qquad |p-q_*|\le e .
\]
We take \(\rho\) twice the analog box radius, accounting for both quadratures. No interpolation assumption on \(p\) is needed for this implication. If \(e=2^{-b}\), rounding the center to \(b\) fractional bits on each quadrature gives an explicit instance by convex interpolation, as checked on every knot. The solver uses arbitrary additional complex errors within the given field bound.

Fix a pole \(z_i=\xi_i+i\eta_i\) and its matching cut from (K1). On each side propagate the corresponding vector \(e_1\) or \(e_2\) from the outer edge toward that cut. Use inward distance \(s\) and the **unnormalized** transfer at \(z_i\) for \(q_0\). Its generator is \(A=-iz_i\sigma_3+R_{q_0}\) on the left and its negative at the corresponding position on the right, so its trace vanishes and the Hermitian part has norm \(\eta_i\). Write \(u\) for the resulting column, \(w=\|u\|_2>0\), \(l\) for the length on this side and
\[
    J(s)=w(s)^{-2}\int_0^s w(a)^2 da,\qquad
    K=l+\sup_{0\le s\le l} J(s)+2\eta_i\int_0^l J(s)\,ds .              \tag{D1}
\]
Here and below \(K\) is a scalar bound, unrelated to the kinetic operator.

**Claim.** If the generator changes by at most \(a\) in operator norm and \(aK<1\), the changed column differs at each \(s\) by at most \(w(s)aK/(1-aK)\). Moreover, for two such generators differing from one another by at most \(e\), the column difference divided by \(w(s)\) is bounded by \(eK/(1-aK)^2\).

Indeed choose a moving special unitary frame with first column \(u/w\). The new generator for the original problem is upper triangular, with diagonal \((w'/w,-w'/w)\) by the first column and zero trace, and off-diagonal of modulus at most \(2\eta_i\) by its Hermitian part. Thus for \(s\ge t\) the original transfer satisfies
\[
 \frac{w(t)}{w(s)}\|S(t,s)\|
       \le 1+\frac{w(t)^2}{w(s)^2}
                   +2\eta_i \int_t^s \frac{w(t)^2}{w(v)^2} dv .
\]
Integrate in \(t\) from 0 to \(s\). This gives the bound \(K\) for the retarded integral operator in supremum norm weighted by \(w\). The usual Volterra formula and geometric series give both estimates, the second by subtraction. The two solutions also satisfy a more precise **angle** bound
\[
                   |\det(u_1(l),u_2(l))|
         \le e\, J(l) w(l)^2 /(1-aK)^2 .                               \tag{D2}
\]
Differentiate the determinant, using zero trace of the common part and the norm bound on the difference. Integrate from zero initial determinant. This last estimate avoids paying the length of the whole record to track the pole position.

For each \(i\) let \(K_i\) bound both sides, \(J_-,J_+\) bound the two final \(J(l)\)'s, and let \(Y_i\) bound
\[
                 e^{-\eta_i W} w_-(l_-)w_+(l_+) / |B'(z_i)| ,
       \qquad B(z)=\prod_j(z-z_j)/(z-\bar z_j) .
\]
The two \(w\)'s refer here to the two independently propagated columns. The symbol \(Y_i\) in this supplement denotes this bound, not a position. Put
\[
              r_i=3 e\,Y_i(J_-+J_+),\qquad d_i=K_i(r_i+e+\rho) .
\]
The tests require \(d_i<1/40\), \(0<r_i<\eta_i\) and disjoint closed disks. On and inside disk \(i\), the two generators for \(q_*,p\) at the probe are within \(a=r_i+e+\rho\) of the center generator. Each column norm is between \((1-1/39)w\) and \((1+1/39)w\). At the cut write each new column as the orthogonal projection onto its analog counterpart plus the remainder. By the subtraction estimate, the two projection coefficients satisfy
\[
         |\alpha-1|,\ |\beta-1|
             \le (1/40)(40/39)^2/(1-1/39).
\]
Thus \(|\alpha\beta-1|<1/10\). Equation (D2) bounds each perpendicular remainder by \(e J(l) w(l)(40/39)^2/(1-1/39)\). In subtracting the determinants, use each perpendicular error once with either the new opposite column or its projection. Since \((40/39)^3/(1-1/39)<6/5\), the two transmissions obey
\[
       |a_p-\alpha\beta a_*|
              \le \tfrac65 e\, e^{r_i W} |B'(z_i)| Y_i(J_-+J_+) .
\]
The normalization of the determinant of the two inward columns to the transmission is multiplication by \(e^{izW}\).

Let \(\Delta_0\) bound the certified excess energy of \(q_*\). By (G1) of [radiation.md](radiation.md), \(a_*=\det(I+H)B\), and on the test circle,
\[
 |a_*|\ge |B'(z_i)|r_i(1-\sqrt{\Delta_0/[4(\eta_i-r_i)]})^2
         \frac{2\eta_i}{2\eta_i+r_i}
          \prod_{j\ne i}
        \frac{1-r_i/|z_i-z_j|}{1+r_i/|z_i-\bar z_j|}.
\]
The square-root term must be below one. The code checks that \(9/10\) times this lower bound exceeds the preceding upper error. Hence \(|a_p-a_*|<|a_*|\) and each disk contains precisely one new pole \(\tilde z_i\), simple. The projection coefficients are used only for comparison and need not be analytic.

Comparing instead the columns for \(p,\tilde z_i\) to \(q_*,z_i\), the change on either side is at most \(w(l)d_i/(1-d_i)^2\) by the subtraction estimate. In fact by the first estimate applied separately the change is bounded by \(w(l)[d_i/(1-d_i)+K_i\rho/(1-K_i\rho)]\). The proportionality \(\tilde b_i\) is fixed by the two nonzero vectors at the same cut as in (K1). We give the exact bound used below, including the uncertainty of the analog center.


Put \(h_i=K_i\rho\). Apply the subtraction estimate with the two separate inverse factors \(1/(1-d_i),1/(1-h_i)\) and generator difference \(r_i+e\). Divide by \(1-h_i/(1-h_i)\) to make the estimate relative to the analog column. The relative change in each column is thus bounded by
\[
     \frac{d_i-h_i}{(1-d_i)(1-2h_i)}\le\frac{d_i}{1-d_i}.
\]
Use the same analog unit direction to project both proportional vectors. The relative change in their ratio satisfies
\[
             |\tilde b_i/b_i-1|\le 2d_i/(1-2d_i)=:p_i.                \tag{D3}
\]
In this formula \(b_i\) is the complex norming ratio at launch. No lower bound on an independently evaluated scattering amplitude at a distant end occurs.

The full excess of \(p\) over the new discrete set is bounded by
\[
      \Delta=\Delta_0+2e\sqrt{W(\Delta_0+4\sum \eta_j)}
                         +W e^2+4\sum r_j .                           \tag{D4}
\]
This follows from the triangle inequality for \(L^2\) and the pole disks. We check \(W\Delta<1/4\), so §3 of [compact.md](compact.md) excludes other eigenvalues, including on the real axis.

### Checking (D1)

[Digitinput.py](code/digitinput.py) verifies the constants in `parameter_*.json` directly from the center of each command. Each per-pole list is \(K_-,K_+,J_-,J_+,Y_i\), all upper bounds. It uses the same ball-enclosed Taylor matrices as [the analog verifier](code/drivecheck.py) with no derivative variables, including the exact inverse on the right side. A binary product tree supplies the incoming vector at every knot. Propagate an initial vector to the two children of a node with the identity and the computed first child matrix respectively. This avoids carrying the wrapping error of a long sequential interval product. Since \(|(\log w)'|\le\eta_i\), across each step of size \(h\) the squared norm lies between \(w_{\rm in}^2 e^{-2\eta_i h}\) and \(w_{\rm in}^2 e^{2\eta_i h}\). The sum of upper bounds times step length through the current step bounds the numerator of \(J\) everywhere on that step. Divide by the step lower bound to use it for \(K\), or the enclosed squared norm at the final point for \(J(l)\). The computation uses the stored spacing and cuts. The dyadic centers are formed exactly before switching to 176-bit balls. Larger scalar bounds are sometimes rounded outward for display or storage. Each rounding used in the proof includes an explicit comparison.

## 2. A bound at any later cut from the initial errors

Here is an algebraic estimate for rational inner matrices. Use it at each cut separately and at either observation time. Write \(D\) and \(\widetilde D\) for the **reflectionless** normalized matrices of the analog and perturbed discrete data respectively. They are rational, unitary on the real axis and identity at infinity. Their determinants are \(B\) and \(\widetilde B\). The singularity condition on \(D\) is
\[
   D(z_i)(1,t_i)^t=0,\qquad
            t_i=b_i\exp(2i(z_i x+2 z_i^2 t)).
\]
Here superscript \(t\) means transpose. Thus
\[
             |\tilde t_i/t_i-1|\le (1+p_i)
                \exp[2 r_i(|x+4z_i t|+2r_i |t|)]-1=:g_i .            \tag{D5}
\]
These formulas compare the discrete data in the Jost proportionality convention, including their time evolution.

The rational matrix \(U=\widetilde D D^{-1}\) is unitary on the real line. Since \(D^{-1}(z)=D(\bar z)^\dagger\) by rational continuation, its only possible finite poles are simple, and
\[
       U=I+\sum_i\frac{A_i}{z-z_i}
              +\sum_i\frac{C_i}{z-\overline{\tilde z_i}} .             \tag{D6}
\]
All matrix norms in the following estimates are induced Euclidean norms. Let \(R_i\) be \(U\) with the \(A_i\) term removed. Let \(a_i\) be a unit column with \(a_i^*D(z_i)=0\). Analyticity of \(UD\) at \(z_i\) gives \(A_i=A_i a_i a_i^*\). For now suppose the shift \(\delta_i=\tilde z_i-z_i\) is nonzero. Put \(P=dD\) with \(d(z)=\prod_j(z-\bar z_j)\), and \(v_i=(1,\tilde t_i)^t\). Evaluate \(\widetilde D(\tilde z_i)v_i=0\) by (D6). Then
\[
  \|A_i\|\le \|R_i(\tilde z_i)\|
       \frac{|\delta_i|\,\|P(\tilde z_i)v_i\|}
                        {|a_i^*P(\tilde z_i)v_i|}.                    \tag{D7}
\]

**Upper residues.** Expand columns of \(P\) about \(z_i\) as \(L_m,R_m^{\rm col}\), starting at degree zero. Denote
\[
  y=\|R_0^{\rm col}\|,\qquad H=|(\det P)'(z_i)|
        =2\eta_i\prod_{j\ne i}|z_i-z_j|\,|z_i-\bar z_j|,\qquad
  c_m=\|L_m\|+|t_i|\|R_m^{\rm col}\|,\qquad
  V=\sum_{m=2}^N c_m r_i^{m-1}.
\]
The second column at the pole is nonzero since the kernel is one-dimensional and \(t_i\) is finite. We have \(L_0=-t_i R_0^{\rm col}\). Consequently \(a_i^*\) annihilates the degree-zero term, and
\[
             |a_i^*(L_1+t_i R_1^{\rm col})|=H/y
\]
by differentiating the determinant. Dividing the denominator in (D7) by \(|\delta_i|\), its lower bound is \(H/y-g_i c_1-(1+g_i)V\). Bound the numerator after the same division also by expansion, now without projection. Thus \(\|A_i\|\le\omega_i\|R_i(\tilde z_i)\|\), with
\[
     \omega_i=
       \frac{y\big[ |t_i|g_i y+r_i(1+g_i)(c_1+V)\big]}
            {H-y[g_i c_1+(1+g_i)V]} .                                 \tag{D8}
\]
The denominator must be positive. The implementation uses
\[
                    y=\frac{\|P(z_i)\|_F}{\sqrt{1+|t_i|^2}}
\]
by the exact kernel relation. This avoids trying to resolve the second column by itself when the norming at the cut is huge. For the column norms in the numerator use upper bounds on the absolute values of their entries before squaring. An upper bound on \(y\) and a lower bound on \(H\) suffice throughout (D8).

**Lower residues.** Use \(U^{-1}(z)=U(\bar z)^\dagger=\operatorname{adj}(U(z))/\det U(z)\) at \(\tilde z_i\). Since \(\det U=\widetilde B/B\),
\[
 \frac{1}{|(\det U)'(\tilde z_i)|}
       \le |\delta_i|\,s_i,\quad
 s_i=\left(1+\frac{r_i}{2\eta_i-r_i}\right)
    \prod_{j\ne i}\left(1+\frac{r_j}{|z_i-z_j|-r_i-r_j}\right)
                  \left(1+\frac{r_j}{|z_i-\bar z_j|-r_i}\right).
\]
This follows term by term using the ratio of distances to old and new poles, and its reciprocal for their conjugates. The two-dimensional adjugate preserves the operator norm. Taking the residue of the inverse and using (D7) gives
\[
           \|C_i\|\le\chi_i\|R_i(\tilde z_i)\|,\qquad
                            \chi_i=s_i(\omega_i+r_i).
\]
All these bounds pass to zero shifts by continuity. For example first approximate those poles by distinct noncoincident points in their disks with the same new launch norming constants. The single-pole Darboux formula is continuous at distinct poles and nonzero ratios. The partial-fraction coefficients are contour integrals on fixed disjoint circles enclosing their respective poles. Neither motion through zero shift nor a zero residue requires division by zero in the formulas for the bounds.

**Closing the estimates.** By (D6) with its own term removed, \(\max_i\|R_i(\tilde z_i)\|\le 1+q\max_i\|R_i(\tilde z_i)\|\) for
\[
 q=\max_i\left[\sum_{j\ne i}\frac{\omega_j}{|z_i-z_j|-r_i}
                +\sum_j\frac{\chi_j}{|z_i-\bar z_j|-r_i-r_j}\right].
\]
The code checks \(q<1\). Thus every upper residue is bounded by \(\omega_i/(1-q)\), every lower one by \(\chi_i/(1-q)\). Let \(m_*\) denote the sum of these bounds and \(h_*=\min_i(\eta_i-r_i)>0\). In particular the coefficient of \(1/z\) at infinity in \(\widetilde D-D=(U-I)D\) is bounded by \(m_*\). Its 11 entry controls the left integrated intensity, giving a difference of at most \(2m_*\) by (11) of [proof.md](proof.md).


## 3. Radiation and the actual measurements

The [radiation bound](radiation.md) now applies relative to \(\widetilde D\) with excess bounded by (D4). Write
\[
 J_0=\pi^{-1}\int_\mathbb R |D_{21}(u)|^2du .
\]
Since \(D\) is unitary on the line, the square root of this quantity for \(\widetilde D\) is at most \(\sqrt{J_0}+m_*/\sqrt{h_*}\). Indeed each partial fraction in (D6) contributes its norm bound divided by the square root of the absolute pole height to the \(L^2(du/\pi)\) bound on the 21 entry of the difference. By (G2), the left integrated intensity difference between the **actual perturbed field** and the original reflectionless reference lies in
\[
       [-b_*,b_*+\Delta],\qquad
 b_*=2 m_*+2\sqrt{2\Delta}\left(\sqrt{J_0}+m_*/\sqrt{h_*}\right).
\]
For a cell take the difference of the two half-line enclosures. The three cuts in each arm and plane use their own bounds.

On any test circle \(|z-c|=r\), \(c\) one of the three disk centers, \(r=49/200\), (D6) gives
\[
 \|U-I\|\le\mu:=\frac1{1-q}
   \left[ \sum_i\frac{\omega_i}{\big||z_i-c|-r\big|}
                        +\frac{\sum_i\chi_i}{h_*+\Im c-r}\right].
\]
All denominators are checked positive. By (G1) applied at the new data the actual two columns there satisfy
\[
  {\cal D}_p=(I+\widetilde H)\widetilde D
               =(I+H_{\rm tot})D,\qquad
   \|H_{\rm tot}\|\le \mu+(1+\mu)\sqrt{\frac{\Delta}{4(\Im c-r)}} .
\]
The two endpoints can use the larger bound \(\gamma\). The code checks \(\gamma<1\). Now use the sharpened test (K2) of [compact.md](compact.md) at **all** sizes with \(s=\gamma/(1-\gamma)\), \(\lambda=s\sqrt{2+s^2}\).

There is a subtlety in applying that test. \(H_{\rm tot}\) can have poles inside the disk, unlike the error for matched data. On the circle \(I+H_{\rm tot}\) is invertible and its determinant and each diagonal entry have winding zero, by scaling \(H_{\rm tot}\) continuously to zero there. Thus the scalar factors removed in the comparison do not change the winding. After their removal, the relative bound in (K2) gives a straight-line homotopy without zero between the two scalar curves on the circle. Finally the actual unmodified scalar is entire for this finite cut. The argument principle therefore gives the ordinary disk count, with no subtraction of fictitious poles from the actual measurement. No regularity of \(p\) other than its stated support and field bound is needed for the \(L^2\) transfer identities.

## 4. Reproducing the finite proof

First verify the specified input analog controls and the nominal output counts in [compact.md](compact.md). For a single case with \(N=32\) and trial 1, from the directory containing `submission/` after building the small libraries as in [README.md](README.md), use

~~~sh
python3 submission/code/drivecheck.py --n 32 --i 1
python3 submission/code/driveout.py --n 32 --i 1
python3 submission/code/digitinput.py --n 32 --i 1
python3 submission/code/digital.py --n 32 --i 1
~~~

[Digital.py](code/digital.py) uses the verified bounds from §1 and the witness in `drive_witness_*.json`. It checks the tests above on both arms, at both propagation times and on **each** local disk. The old reflectionless matrices \(P\) and intensity coefficients, \(J_0\) by residues, polynomial approximation of the cut transfer and its contour test all use the same verified functions as the analog proof. Bounds for (D8) are computed by polynomial composition at \(z_i+w\), including **all** Taylor coefficients. Each reported upper error is explicitly compared with its ball enclosure. No test requires an assumption on accuracy of the numerical design or PDE integrator. The program checks the documented inputs of the analog proof. As with other multistep certificates, an output check by itself does not verify the previous stages.

The `digital_N_i.npz` command file contains two integer matrices `I,Q`, a scalar `bits` and a spacing `h`. The rows are A, B. For row \(a\) and knot \(j\), transmit
\[
             2^{-\mathtt{bits}}(\mathtt{I}[a,j]+i\,\mathtt{Q}[a,j])
\]
at \(x_j=(j-m/2)h\) where \(m\) is the last knot index. Interpolate **linearly** and set the field to zero outside the record. These are explicit finite binary inputs. We use signed words with the specified number of fractional bits and enough integer bits for their range. No strict Fourier cutoff is implied by linear interpolation. The exact integer rounding from the centers is also checked in the verifier. The matching `.json` gives intensity contrast endpoints in units of \(10^{-8}\), the hard population contrast numerator (divide by its corresponding nominal file's \(L\)), and per-arm bounds including the individual spectral disks and norming errors.


## 5. Verified commands

**Computer-assisted results.** Each link gives the entire command for one pair of pulses. Bounds are rounded outward across both arms. The error budget \(e=2^{-b}\) applies **relative to the exact analog setting in absolute field units** and includes the rounding. It is not an additional allowance on top of that rounding. The global pole and relative norming bounds apply separately to every matched pole, through the launch data. The last two columns give measurements on unit cells after evolution to \(T=1/2\). Divide the last column by \(L\) for the hard-count contrast.

| Pair \(N,i\) | Fractional bits \(b\) | \(\max r_i\) | \(\max p_i\) | \(W\Delta\) upper | \(\mathcal C\) | \(L\mathcal S\) |
|---|---:|---:|---:|---:|---:|---:|
|[32, 0](results/digital_32_0.npz)|24|\(1.281\,10^{-6}\)|.004308|.235457|[−.37907, −.35501]|−1|
|[32, 1](results/digital_32_1.npz)|24|\(3.427\,10^{-6}\)|.008420|.052009|[.21347, .22072]|2|
|[64, 0](results/digital_64_0.npz)|28|\(6.637\,10^{-8}\)|.000225|.043516|[.11657, .11993]|3|
|[128, 0](results/digital_128_0.npz)|34|\(1.716\,10^{-9}\)|.00001655|.206251|[.60769, .61019]|11|

All 24 counts per pair agree with those of the matched analog commands, including both launch and observation. For example, the [full record for 128 poles](results/digital_128_0.json) gives launch \(\mathcal C\) in [.19958582, .20094017], output in [.60769120, .61018600], and \(L\mathcal S\) changing from −10 to 11. The 128-pole control has spacing \(1/16\) and \(12{,}289\) knots per arm. In checking this example, holding the probe radius as a 320-bit ball caused an inconclusive sign check after composition with the high-degree polynomials. The radius is now evaluated from the exact fraction \(49/200\) at the same precision as that composition, \(3N+384\) bits.

For the entire series use `bash submission/reproduce.sh digital`. Verifying the 128-pole witnesses alone, from the directory containing `submission/` after building, uses

~~~sh
python3 submission/code/drivecheck.py --n 128
python3 submission/code/driveout.py --n 128
python3 submission/code/digitinput.py --n 128
python3 submission/code/digital.py --n 128
~~~

