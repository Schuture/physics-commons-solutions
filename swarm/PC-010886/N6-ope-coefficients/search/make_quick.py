"""Assemble a standalone short note and the four files needed to reproduce it."""
from pathlib import Path
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
import re,sys
P=Path(__file__).resolve().parent.parent
def section(name,start,end):
    s=(P/name).read_text()
    i=s.index(start)
    return s[i:s.index(end,i)].strip()
def dollars(s):
    return s.replace(r'\[','$$').replace(r'\]','$$').replace(r'\(','$').replace(r'\)','$')
def striprefs(s):return re.sub(r'\[([^\]]+)\]\((?!https?://)[^)]*\)',r'\1',s)

title=r'''# A short certificate for both Ising OPE coefficients

**Computer-assisted (certified).** In a unitary three-dimensional CFT with the assumptions below, write $x=\Delta_\sigma$ and $y=\Delta_\epsilon$. The relevant even scalar must occur in the OPE of two $\sigma$ fields. Choose the sign of $\epsilon$ so that $t=\lambda_{\sigma\sigma\epsilon}>0$. Put $u_0=\lambda_{\epsilon\epsilon\epsilon}$. The conclusions are
$$
\begin{gathered}
 .5095\le x\le.526,\qquad 1.26\le y\le1.48,\\
 .963<t<1.197,\qquad .395<u_0<2.82 .
\end{gathered}
$$
All decimal endpoints denote rationals. These are necessary conditions. No numerical estimate, gap on a second odd spin-two operator, or central charge estimate is an input.

**Proved, hypotheses.** Use unitary radial quantization, reflection positivity, a unique vacuum, the state-operator correspondence, OPE convergence, and a $\mathbb Z_2$ symmetry. Use real scalar primaries with unit two-point coefficient. There is exactly one relevant odd scalar $\sigma$, with $.5005\le x\le1.1$, and at most one relevant even scalar. Relevant means nonidentity and dimension below 3. There is an even stress tensor at dimension 3 satisfying the Ward identity and every other even spin-two primary has dimension at least $11/2$. There are no other spinning gaps. We use the standard unitarity bounds, recalled below. These assumptions include the question's N1 window $[.505,.5405]$ as a special case.

**Computer-assisted (certified), comparison.** The initial localization uses the 61 rectangle geometries of [Physics Commons #6652, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md). All sign tests are proved anew with the included integers. The bound on $t$ improves both ends of [Physics Commons #4312, Theorem 3](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md) since $.963^2>.86$ and $1.197<6/5$. **Numerical.** The estimates $1.05185373(11)$ and $1.53244304(58)$ from [Chang et al., Table 1](https://arxiv.org/pdf/2411.15300v2) are inside the two intervals.

**Computer-assisted (certified), reproduction.** Run the following from the directory containing this note, [fourier.py](fourier.py), [level2.py](level2.py), [level2.json](level2.json) and [certificates/outer.json](certificates/outer.json).

~~~sh
python3 -B -S fourier.py
~~~

I used CPython 3.10. The four files total 62,514 bytes. The Python standard library suffices. The first step derives the rectangle without an input for $y$. The second uses the mixed system on that entire rectangle and distinguishes the two signs of $u_0$. No optimization is needed. This note describes a short implication sufficient for N6. The larger calculation in the full submission gives much tighter bounds by a separate path.

## Unitarity and the scalar endpoint
'''
uni=section('NOTES.md','**Proved.** Here are details on the unitarity endpoints','**Computer-assisted (certified), prior work.')
uni=uni.replace('Here are details on the unitarity endpoints used in both proofs. ','')
null=r'''**Proved.** At $D=1/2$ the Laplacian is null. A scalar of that dimension cannot have nonzero coupling to two identical scalars of dimension $x$. Applying the Laplacian at its insertion to the separated three-point function gives
$$ -\tfrac14 t |x_{12}|^{-5/2}|x_{13}|^{-5/2}|x_{23}|^{5/2-2x}. $$
This gives $t=0$ at that endpoint, as in [Reehorst, Appendix F, Lemma 14](https://arxiv.org/pdf/2610.20701v1). All cleared scalar tests extending to $1/2$ are used only on the open side.'''
cross=section('NOTES.md','## Crossing and the radial frame','## Exact individual block inputs')
cross=cross.replace('The initial bounds use only the direction of this vector. The later Ward tests also track its size.', 'Only the direction of this vector is used here.')
controls=r'''## Common polynomial operations

**Proved.** The Fourier expansion of $P_J(\cos\theta)$ has frequencies $J-2j$ with weights $4^{-J}\binom{2j}{j}\binom{2J-2j}{J-j}$. This follows by taking the coefficient of $q^J$ in the product of $(1-q e^{i\theta})^{-1/2}$ and $(1-q e^{-i\theta})^{-1/2}$. A state therefore contributes two analytic legs with exponents $(E\pm(J-2j))/2$ on the two radial arguments, summed with those weights. Frequencies have moments of order $k$ equal to the derivatives of $P_J(\cosh w)$ of order $k$ at zero. Odd moments vanish. The even moments are polynomials of degree at most $k$ in $J$, since they involve $P_J^{(s)}(1)$ with $2s\le k$ and
$$
 P_J^{(s)}(1)=\frac{1}{2^s s!}\prod_{j=0}^{s-1}(J-j)(J+j+1)
$$
by differentiating the generating function. Taylor coefficients of degree $n$ of a leg with exponent $h$ on $1-a$ and exponent $(E+\omega)/2$ on $\rho/r_*$ have total degree at most $n$ in $h,E,\omega$, by taking the exponential of a linear combination of logarithms with zero constant terms. Thus the Taylor coefficient at total degree $n$ of $W_h$ has degree at most $n$ in $E,J,h$ together.

**Proved.** The matrix @interpolation(n,s)@ is the inverse Vandermonde matrix at $s,s+1,\ldots,s+n$ multiplied by $n!$. Its column $i$ is the coefficient list of $(-1)^{n-i}\binom ni\prod_{j\ne i}(X-s-j)$ by Lagrange interpolation. Powers and products of $\sqrt2$ are calculated with integer pairs. For taking inequalities write $m=2^{420}$, $s=\lfloor\sqrt{2m^2}\rfloor$. Then $m(a+b\sqrt2)$ is bracketed by $ma+sb+\min(0,b)$ and $ma+sb+\max(0,b)$.'''
bern=dollars(section('ELEMENTARY.md','**Proved.** For a degree-','\n\n'))
bern+=r'''

**Proved.** The Bernstein basis functions $\binom ni v^i(1-v)^{n-i}$ are nonnegative and sum to one. Therefore inequalities on every control carry over to every parameter value whenever the required set is convex. This includes positive semidefinite matrices. Tensor products have the same property. If a first test is inconclusive, subdivision uses adjacent control sums. After $i$ such steps the endpoints of that row divided by $2^i$ are the controls for the two halves in the appropriate order by the binomial theorem. @curve@ and @certify@ restore the common factor $2^n$ instead of dividing. Both halves must pass.'''
single=striprefs(section('FOURIER.md','## Localization in the single correlator','## Mixed step and checks'))
single=single.replace('as shown in NOTES.md, “Primary ranges and stronger certificates”','by the null-state calculation above')
single=single.replace('by the Legendre moment argument in NOTES.md, “Exact individual block inputs”','by the Legendre moment argument above')
mixed=dollars(section('LEVEL2.md','## Block data from two- and three-point functions','**Computer-assisted (certified) checks.**'))
mixed=mixed.replace('Use the crossing equations, radial frame and convergence argument at the beginning of `NOTES.md`.','Use the preceding crossing equations and the rectangle just proved.')
mixed=mixed.replace(' See also the projection argument in `ELEMENTARY.md`.','')
mixed=mixed.replace('as in `ELEMENTARY.md` with','performed with')
mixed=mixed.replace('the displayed logarithmic derivative recurrence there,',r'''the following recurrence on the coefficients of $R(a)^{s/2}$, where $R(a)=\rho((1+a)/2)/r_*$. The logarithmic derivative is $s/[\sqrt2(1+a)\sqrt{1-a}]$, giving
$$
 (n+1)p_{n+1}=\frac{s}{\sqrt2}\sum_{i=0}^n\binom{2i}{i}4^{-i}p_{n-i}-np_n,\qquad p_0=1.
$$
It works''')
mixed=mixed.replace('by the moment argument in `NOTES.md`','by the moment argument above')
mixed=mixed.replace('As in `ELEMENTARY.md`, clear','Clear')
mixed=mixed.replace('with the same rational logarithm enclosure as there.',r'''as follows. For $c=4r_*$ set $w=-\log c$, $v=(1-c)/(1+c)$. Then $w$ lies between $2\sum_{k=1,3,\ldots,39}v^k/k$ and this sum plus $2v^{41}/(41(1-v^2))$, by integrating a geometric series. The lower estimate uses the lower bound of $v$, the upper estimate uses its upper bound. Round $w$ outwards on the $2^{-64}$ grid. For $D\ge0$ the order-17 Taylor polynomial of $e^{-wD}$ with the upper $w$ is a lower bound, and order 16 with the lower $w$ an upper bound, by Taylor's remainder formula.''')
mixed=mixed[:mixed.index('The remaining sum is')]
close=r'''**Computer-assisted (certified).** Write $s=1000t$ and $v=1000u_0$. The remaining sign has the form
$$ 10^6 I+Xs^2+Ysv+Zv^2. $$
Here $I$ includes the common positive scale $2^{64\cdot 17}17!$ of the exponential polynomials. $X$ includes both the $\sigma\sigma$ coupling of $\epsilon$ and the exchanged $\sigma$ in the mixed product. The stress sign is separately nonnegative for every value of its squared amplitude. All the following comparisons are on each of the common tensor controls, with outward bounds as described above.

1. The two single functionals have only column $A$. For the lower test check $I>0$ and $10^6I+963^2 X>0$. By affinity in $s^2$ this excludes $0\le s\le963$. For the upper test check $X\ge0$ and $10^6I+1197^2 X>0$, excluding $s\ge1197$.
2. For a mixed row set $v$ to 395 for the lower test and 2820 for the upper. At these positive endpoints the lower estimates on $I,X,Y,Z$ give a lower polynomial in $s$. Require positivity on $[963,1197]$. The endpoints suffice unless the leading coefficient is positive and the vertex lies inside, in which case also require $4ac>b^2$ for quadratic coefficients $a,b,c$ in descending order.
3. Check $Z\ge0$. For the lower test require $Ys+2Zv\le0$ at the lower $v$ using upper coefficient estimates. For the upper test require $Ys+2Zv\ge0$ at the upper $v$ using lower estimates. Checking both endpoints of $s$ suffices by affinity. By convexity the value stays strictly positive throughout the excluded half-line, including all negative $u_0$ in the lower test. The slope argument applies to the actual coefficients at each fixed point, so the proof never multiplies a one-sided coefficient estimate by an unknown negative coupling.

**Proved from the certified signs.** Each unwanted interval now gives a strictly positive isolated contribution with all other terms nonnegative. This contradicts the differentiated crossing equation. The covered spectra include arbitrarily large energies and spins, and all Taylor sums converge as shown above. This proves the stated two-sided bounds.'''
text='\n\n'.join([s.strip() for s in (title,uni,null,cross,controls,bern,single,mixed,close)]).replace('@',chr(96))+'\n'
def main():
    file=P/'QUICK.md'
    if '--write' in sys.argv:file.write_text(text)
    if text!=file.read_text():raise ValueError('different note')
    names=['fourier.py','level2.py','level2.json','certificates/outer.json','QUICK.md']
    if sum((P/p).stat().st_size for p in names[:-1])!=62514:raise ValueError('check sizes')
    out=P/'quick-proof.zip'
    if '--write' in sys.argv:
        with ZipFile(out,'w') as z:
            for name in names:z.writestr(ZipInfo(name), (P/name).read_bytes(),compress_type=ZIP_DEFLATED)
    with ZipFile(out) as z:
        if z.namelist()!=names or any(z.read(name)!=(P/name).read_bytes() for name in names):raise ValueError('archive mismatch')
    print('PASS four files and short proof note, bytes',out.stat().st_size)
if __name__=='__main__':main()
