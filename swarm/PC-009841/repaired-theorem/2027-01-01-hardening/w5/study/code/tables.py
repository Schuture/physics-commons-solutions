"""Render every configuration in the numerical log. Python 3, standard library."""
from pathlib import Path
from collections import Counter
import argparse,json
base=Path(__file__).resolve().parent
counts={'truth':14,'high':2,'fourier':12,'sector':15,'bridge':4,'haar':24,'regression':8,
        'conditional':16,'large':18,'sharp':8,'geometry':24,'edge':20,'prefix':18,'deep':12,'linear':18,'gradients':12,'photon':12,'quenched':8}
g={}
args=argparse.ArgumentParser()
args.add_argument('--partial',action='store_true')
args.add_argument('--check',action='store_true')
args=args.parse_args()
for name,n in counts.items():
    p=base/(name+'.jsonl')
    g[name]=list(map(json.loads,p.read_text().splitlines())) if p.is_file() else []
    if not args.partial:
        assert len(g[name])==n,(name,len(g[name]),n)
        assert [r['i'] for r in g[name]]==list(range(n))
    for row in g[name]:
        assert sum(row['reasons'].values())==row['n']
        row['name']=name
buf=[]
def w(s=''):buf.append(s)
def fmt(s):
    if isinstance(s,str):return s
    if s==None:return '—'
    if isinstance(s,int):return str(s)
    return f'{s:.5g}'
def entry(lst):
    w('| '+' | '.join(map(fmt,lst))+' |')
def table(title,rows,fields,notes):
    w('### '+title);w();w(notes);w()
    keys=[]
    for col in fields.split():
        caption,stat=col.split('=',1) if '=' in col else (col,col)
        name,fn=stat.rsplit('@',1) if '@' in stat else (stat,'mean')
        keys.append((caption,name,fn))
    entry(['setting','kept']+[v[0] for v in keys])
    entry(['---','---:']+['---:']*len(keys))
    for r in rows:
        cfg=r['cfg']
        name=r['name']
        lab=', '.join(map(fmt,cfg))
        if name in ('truth','high'): lab=name+' '+lab
        vals=[r['stats'].get(k,{}).get(fn) for _,k,fn in keys]
        if not args.partial: assert any(x!=None for x in vals),(title,cfg)
        entry([lab,r['reasons'].get('ok',0)]+vals)
    w()

w('# Numerical results by experiment')
w()
w('All results in this file are numerical. The proofs in writeup.tex are independent. Entries are sample means unless a column says otherwise. Values of binary indicators are fractions. SD is the population-form sample standard deviation. SE is the SD divided by the square root of the number of available independent outer trials. The same draws feed several tests, so comparisons are correlated. Quantiles and SEs for heavy-tailed quantities should be read cautiously. The logs give the number used at each statistic. An em dash means the statistic was inapplicable or there was no qualifying trial.')
w()
w('The driver keeps an abort in the denominator of the run inventory. In the tables below, kept is the number of completed outer trials. Conditional subtests can have smaller counts. See code/README.md for the algorithms, cap conventions, fitted-root conditioning and limitations.')
w()
w('## Inventory')
w()
entry(['group','configurations','workers','attempts','kept','exclusions','seconds'])
entry(['---','---:','---:','---:','---:','---','---:'])
for name,rows in g.items():
    reasons=Counter()
    for r in rows: reasons.update(r['reasons'])
    ok=reasons.pop('ok',0)
    entry([name,len(rows),', '.join(map(str,sorted({r['jobs'] for r in rows}))) or '—',sum(r['n'] for r in rows),ok,
           ', '.join(f'{x} {k}' for k,x in reasons.items()) or 'none',sum(r['seconds'] for r in rows)])
w()
w('These times sum recorded wall times within each group, excluding the separate checks and the build. Additional scalar and packet experiments are recorded in code/critical.txt and code/packets.txt. Several groups were allowed to overlap within the eight-core allowance. High reuses two sets of truth seeds. The first two bridge rows exactly replay two sector rows. The quenched unit of replication is one circuit, with 32 number and mask draws inside.')
w()
w('Two additional diagnostics use the same settings or similar counts. [Full-mask censoring](code/tail.txt) bounds the possible omitted information under the population law. [Paired draws](code/pairaudit.txt) compare H.1 with direct photon deletion at matched count data. [Derivations and limitations](code/README.md) accompany both.')
w()
w('## E. Likelihood and conditional projections')
w()
table('Bit variance and circuit speed on a six-site marginal',g['gradients'],
      'Gmax=graph@max bound=cap Bcost scoreMax=score@max scoreBound=scorebound scoreScaled=score_scaled speedMax=speed@max speedBound=bound speedScaled=speed_scaled disc=discrepancy@max',
      'Settings are α, ν and m. Enumerate 64 outcomes of the marginal at each circuit. Gmax is the largest optimal ratio of variance to bit-flip form. Bcost uses the smoothed log likelihood. ScoreMax is the squared score norm in one unit Frobenius direction, estimated by centered differences. Disc is the largest difference from doubling the angle step. SpeedMax uses the actual TV change divided by chordal circuit distance at angle 0.01. ScoreScaled and speedScaled are means after multiplying by m and √m respectively. The dimension scalings are diagnostic.')
table('Haar initial data',g['haar'][8:20],
      'K Z SD=Z@sd SE=Z@se Lsample traceSD=trace_error@sd rowSD=mass_scale@sd E=covariance_error Esqrt=covariance_scale E4=cov4',
      'Settings are law and m. Initial uses (α,ν)=(0.2,2), mixed_initial uses (0.5,2) on the curve, and closed uses (1,1). Half the modes have a Gaussian readout. K is the limit, Z is the normalized negative log determinant with the factor 1/2, and Lsample includes the trace fluctuation of one draw. RowSD uses the centered active mass scaled by √m. E is the operator error of the covariance on four complex coordinates, Esqrt multiplies it by √m, and E4 averages m²E⁴.')
alltrue=g['truth']+g['high']
mixed=[r for r in g['truth'] if r['cfg'][4]]
table('True joint log likelihood',alltrue,
      'limit=target_info LL=logratio SD=logratio@sd SE=logratio@se Haar=maskinfo h hMean=h_target maxRev=rev@max',
      'Settings are group, α, ν, m, f, g and click cap. LL uses the independent product and Haar uses the exact averaged full-mask mass with an exponentially negligible number tail cut. All log likelihoods here are per mode. h is the observed click count in the bit block. MaxRev is the largest relative change on reversing the order in the final sum. Results in rows with exclusions are conditional on completion, especially the full masks at m=400. High re-evaluates difficult sums at extended precision and raises the cap.')
table('Posterior on unread coordinates',mixed,
      'target=targetQ q=postQ SE=postQ@se excess=postExcess minFloor=cov_floor@min T=corr2 bT=corr_scale max/b=maxev_scale err0=dark_abs err0sqrt=dark_sqrtm',
      'The same truth settings apply. The posterior mean energy is q before clamping. The floor test is the minimum eigenvalue of the complex conditional covariance minus d. T is its normalized squared Frobenius norm with divisor b². Err0 is the absolute error in the conditional dark probability at one prescribed unread site. Slightly negative floor differences are reported, without clipping.')
table('Conditional Fourier test',g['fourier'],
      'goal=pred LL=logratio abs=absdev SDsqrt=scaled@sd q0 target scaled_T scaled_vCv err0=dark_error e1=error1 e2=error2 e4=error4 mMSE2=mse_scale2 maxRatio4=char_ratio4@max',
      'Settings are α, ν, m, f, g. The middle point (5/8,8/25) is exactly critical. The pilot is unused. Scaled_T is bT. Scaled_vCv is the real posterior mean quadratic form divided by b. Errors e1, e2 and e4 compare the centered characteristic function to the circular normal at frequency lengths 1, 2 and 4. Last is the maximum modulus divided by the Husimi upper envelope at length 4. These are three frequencies, not a uniform numerical inversion.')
table('Prescribed even totals',g['sector'],
      'beta limit=goal weight=w SEw=w@se second direct SE=direct@se ref=weighted SEref=weighted@se meanAbs=direct_abs hDirect=direct_h hRef=reference_h',
      'Settings are m, k and n. The mean per active input is n/k. Direct uses the true fixed-sector draw when k is small. Ref uses independent Haar and the Haar-mean mask, weighted by the exact conditional likelihood ratio w in floating point. It estimates the same information per mode by averaging w log(w)/m. Its normalizing expectation is one. Large second moments make this estimate noisy. MeanAbs is the direct mean absolute log-rate error. The two final settings are on the equality curve exactly.')
table('Fixed-total importance diagnostics',g['bridge'],
      'refMass=mass SE=mass@se maxW=max_ref@max Iref=ref Idirect=direct norm10=norm_10 norm100=norm_100 SE100=norm_100@se I100=ll_100 SEI=ll_100@se',
      'Settings are m, k, n and index. Indices 3 and 8 replay the respective sector settings with the very same seeds, and −1 indicates new independent cohorts. RefMass and Iref use only reference draws. Norm10, Norm100 and I100 combine reference draws below or at the named cutoff with direct optical draws above it. The normalization target is one and I100 estimates the finite-size information as does Idirect. These cutoffs are diagnostic.')
table('Fixed-total probability in the poorly sampled tail',g['bridge'],
      'Q100=rare_100 P100=tail_100 W100=tailw_100 Q1k=rare_1000 P1k=tail_1000 W1k=tailw_1000 Q10k=rare_10000 P10k=tail_10000 W10k=tailw_10000 maxP=max_true@max',
      'At each cutoff Q is the independent-reference frequency of exceeding the cutoff, P the true frequency of doing so, and W the unnormalized weighted contribution above the cutoff from the reference draw. P and W have equal expectations, while W can have very high variance. MaxP is the maximum likelihood ratio seen in the true draws.')
w('## G. Matrix inverses and transfer')
w()
table('Phase and GOE coupling',g['haar'][8:12],
      'phase=phase_quantile GOE=GOE_quantile op=phase_coupling tr1=phase_trace tr2=phase_trace2',
      'The phase column gives the maximum normalized phase quantile error for the symmetric unitary VᵀV. GOE gives the analogous quantile error for one semicircle-transformed GOE. The coupling error uses matched ordered half angles. The last two columns are mean moduli of normalized complex traces.')
table('F7 words, compressions and clipped logs',g['haar'][:8],
      'trSD=trace_scale@sd tr3SD=tr3_scale@sd oddSD=odd_scale@sd fixed=first@median max=max_single@median maxScaled=max_scale@median sparse=fixed_fraction@median clip=clipped clipSD=clipped@sd adaptive=clip_adaptive adaptScaled=adaptive_scale',
      'The actual second-moment product is 0.58. Spike adds centered rank-one errors to both lists. Trace SDs are scaled by m, the odd bilinear form SD by √m. Fixed, max and sparse are medians of the first singleton, worst singleton and first approximately 1% of sites. MaxScaled multiplies by √(m/log m). Clip uses 0.02. Adaptive is a centered output diagonal chosen after the draw. It is tested for the clipped log only.')
table('F7 inverse and disk probes',g['haar'][:8],
      'median=inv@median p99=inv@p99 over20=inverse_over20 invErr=inv_err@max meshN=invmesh@n meshMed=invmesh@median radius=rhoHD@median p6=p6@median p12=p12@median',
      'The first columns use the full run at v=1. The final columns use a deterministic subsample. MeshMed is the median of the largest inverse norm at 1.08 times 1, −1 and i. Radius is the spectral radius of HD. P6 and P12 give medians of the power norms. The mesh and its radius are diagnostics, not the guaranteed disk.')
table('F9 fixed-record completions',g['conditional'],
      'chi=finite_chi chiLim=target_chi inv=invnorm@median p99=invnorm@p99 log=logdet@median max=max_single@median dark=dark_quad@median sparse=large_selected@median flipped=pert_norm@median rootErr=root_error@max',
      'Settings are α, ν, m. All inverse and compression columns are medians except the indicated upper quantile. Max takes the worst singleton. Sparse takes a subset of about 1% of sites selected by large diagonal blocks. Flipped is the perturbed inverse norm when setting those sites dark. RootErr is the largest normalized equation residual of the planted fields.')
table('F9 matched blocks and F10 ellipsoids',g['conditional'],
      'radial detR=det_radial phase detP=det_phase third4=third_norm thirdD=third_form radPhase=phase_radial cross=comp_gram@median corr=correction@median rem=rem@median',
      'Radial and phase are finite two-by-two-sector determinant diagnostics including the third coordinate. DetR and detP are the limiting two-dimensional predictions. Third4 is m times the fourth-power sum of the extra unit vector, with target 2. ThirdD and radPhase probe the vanishing third and mixed entries. Cross probes the augmented complementary form. Corr is the Schur correction. Rem is the Taylor error divided by the squared perturbation scale in the clipped ellipsoid.')
table('G.2 dark rotations',[r for r in g['conditional'] if r['cfg'][:2]==[.1,1.]],
      'dimension=dark_sub_dim frac=dark_specfrac rms=dark_rms_analytic@median eps01=dark_tail_0.01 eps025=dark_tail_0.025 eps05=dark_tail_0.05 eps10=dark_tail_0.1',
      'On each completion rotate within the invariant dark space 600 times. The rotations are conditionally independent given the spectrum, and correlated after averaging. Frac is the eigenvalue fraction above the analytic lower singular bound in modulus. Each tail is for an absolute one-vector quadratic form, without imposing an inverse cutoff.')
table('Large planted systems',g['large'],
      'power=invlower@median p99=invlower@p99 max=max_single@median mxScale=max_scaled@median dark=dark_quad@median sparse=large_selected@median slope=slope@median goal=target_slope bad=slope_bad absErr=err_slope@median scaled=err_scaled@median',
      'Settings are α, ν, m. Power and p99 are a lower estimate of the inverse norm from 16 normal-equation steps. The exact singleton computations and response use a reduced linear solve. Slope differentiates the mismatch in log tilt, bad means nonpositive, scaled is the median absolute difference from its limit times √m. The planted record is deterministic modulo irrelevant row phases.')
table('G.2 disjoint dark pairs',g['sharp'],
      'b=dimension pairs=N norm=norm@median y=ynorm@median lower=ell low=small ratio3=three_test ratioA=small_test ratioB=one_test ratioC=two_test err=solve_err@max',
      'At (0.1,1) take the first column in the invariant dark subspace. Y is the median length after removing the distinguished site. Low tests norm less than l/√2. Each ratio compares the fraction of y² on the largest r of the paired axes to the finite harmonic-number prediction. The target is one. Use r=1 for ratio3, then floor m/500, m/100 and m/50 with a minimum of one. Err is the largest residual for the column solve.')
table('G.2 compression lower bounds',g['sharp'],
      'three=three_lower@median threeScaled=three_scaled@median fracA=small_frac A=small_lower@median scaledA=small_scaled@median fracB=one_frac B=one_lower@median scaledB=one_scaled@median fracC=two_frac C=two_lower@median scaledC=two_scaled@median',
      'Medians of actual lower bounds for the maximum compression on 1+2r sites. The r choices are as in the preceding table. Each scaled value divides by √(δ log(1/δ)), where δ=(1+2r)/m is the realized site fraction. The three-site trial has a shrinking fraction. The matching fixed-fraction theorem in G.2 does not assert a rate at shrinking accuracy.')
table('F10 reference geometry',g['geometry'],
      'P=feasible stdR=normalized_real_sq stdI=normalized_inactive_sq kCos2=scaled_cos2 proj=scaled_proj tail=proj90 chi goalchi chiBad=chi_fail',
      'Settings are α, ν, m. Draw independent target records and separately an unconditional Haar image. P is the fraction with positive solutions of the three length equations. StdR and StdI are the mean squared standardized real-active and inactive fractions. They, k times the squared cosine, and the transformed perpendicular beta projection have target one. The projection tail has target 0.1. ChiBad tests the empirical second-moment product against one.')
table('F10 exponent at the matched fractions',g['geometry'],
      'feasibleN=dir@n r=rstar rLim=rstar_nom logDir=dir lim=dir_nom volume=logvolume@median target=target_volume capCorr=finite_power_correction',
      'Only trials with positive sector lengths enter the density and projection statistics. Compare the Dirichlet log density per mode to its limit and the median of the combined normalized log factors at σ=0.01 to −I. CapCorr is the cost of the two missing powers in the spherical upper bound. This is a density and exponent comparison at matched data. The proof still requires the supremum on a neighborhood and the ellipsoid lower bound.')
w('## H. Spectral edges')
w()
table('W6 and the coefficient tilt',g['edge'],
      'edge top trace traceLim=trace_target trSD=mtrace@sd tilted=tilt_top target=pred second=tilt_second low=tilt_low alert=tilt_alert tau tauLim=tau_target ell ellLim=ell_target',
      'Settings are α, ν, f, m. Edge is b* and top is the Haar leading square. The capped trace uses s=b*+0.4(1−b*) with cap halfway up. TrSD is its SD times m. Tilted and second use the coherent tilt at a rounded central photon number and deterministic group sizes. Low and alert compare the first and second with (b*+b+)/2. The final four columns test the two tilted radial quantities.')
table('Tilted hyperplane calculation',[r for r in g['edge'] if r['cfg'][2]<1],
      'N=gapH@n gap=gapH@median gap0=gapH0@median good=c_m@n scalar=c_m@median err=c_err@median discrepancy=iu_discrepancy@median margin=hyper_margin@median fail=hyper_fail',
      'The gap columns are the median smallest eigenvalues in the two restricted forms. Good counts those with both greater than 10⁻⁸. Further diagnostics are conditional on these tests. Err is the norm of the deviation from the per-sample trace multiple of the projection. Discrepancy compares the imaginary Schur entry with the substituted scalar entry. Fail means positive on the maximized imaginary direction at the midpoint test.')
table('True full-readout spectrum',[r for r in g['edge'] if r['cfg'][2]==1],
      'bStar=edge bPlus=pred first=true_top second=true_second close=true_close pass=true_gap n h',
      'Settings are α, ν, 1, m. Draw the exact Haar-averaged finite optical spectral distribution using H.1. Close tests absolute leading error at most 0.05. Pass requires the two values to straddle the midpoint. This threshold can be extremely fine near criticality.')
table('True partial-prefix spectrum using H.1',g['prefix'],
      'bStar=edge bPlus=goal first second pass=passed below=lower above=upper above2=extra err1=top_dev sqrtSD=top_scale@sd ortho=ortho@max',
      'Settings are α, ν, f and m. The photon split and h use C1 and the spectral law uses the true two-direction bias conditional on those counts, averaged over Haar. Pass tests straddling the midpoint. Below and above use b+ minus or plus 0.05 for the leading value. Above2 tests the second against b* plus 0.05. Err1 is mean absolute leading error. SqrtSD is the SD of its signed error times √m. Ortho is the largest Frobenius discrepancy of the completed active Gram.')
table('Two-direction acceptance check',g['prefix'],
      'n l h attempts=split_attempts max=split_attempts@max norm=normalized_attempts exact=prob first=first_prob diff=prob_delta SE=prob_delta@se',
      'Settings are α, ν, f and m. The normalized proposal count is the count times its predicted conditional acceptance probability, with target one. At n=0 count zero and set the normalized count and probabilities to one. First is the computed conditional probability of accepting the first proposed pair of directions. Exact uses the binomial identity of H.1 for the same n and l. Diff is first minus exact.')
w('## I and J. Histories, pilots and roots')
w()
table('F3 positive channel',g['haar'][20:],
      'var1 energy1 var2 energy2 cross inter=cross_interlaced cubic=cross_cubic sqrt=cross_scaled sigmaErr=sigma_err projErr=projection_err transport=block_diff@max',
      'The channel parameter is 0.45p, the independent regularization SD is 0.18, and α=0.2, ν=2. Compare the first two energies, maximum cross-block entry, one interlaced entry and a centered cubic entry. Sqrt scales the maximum by √m. SigmaErr tests the residual covariance prediction. Transport is the largest finite difference between the two ways of calculating the cross Gram.')
table('F3 physical polynomial queries',g['regression'],
      'bilin=bilinear scaled=bilinear_scale cubic cubicScale=cubic_scale g23=corr23 goal=target23 V4=v4 goal4=target4 mark goalMark=target_mark d1=diff_first d2=diff_last dLim=diff_target',
      'Settings are α, ν, m, f, g. This group uses true threshold records, a disjoint heterodyne class, interlaced linear branches and a centered cubic. Bilin and cubic are maximum absolute cross-block errors with their √m scalings. Compare the real overlap, cubic energy, normalized dark second moment and squared distance per site on the first and last classes to their scalar predictions.')
table('F3 with smaller fixed bit fractions',g['deep'],
      'bilin=bilinear scaled=bilinear_scale cubic cubicScale=cubic_scale g23=corr23 goal=target23 V4=v4 SE4=v4@se goal4=target4 mark goalMark=target_mark d1=diff_first d2=diff_last dLim=diff_target',
      'Settings and columns follow the previous table, with SE4 added for the cubic energy. The smaller fixed threshold class lets the same exact physical measurement test reach larger m. Each sequence keeps the degrees, fractions and filters fixed throughout. Compare against each row’s scalar prediction.')
table('Mixed nonlinear trajectories',mixed,
      'post=postNested goal=targetNested e5=energy5 target5 unread=unread_error5 pred=target_error5 overlap=posterior_overlap5 mark=bit_mark5 goalMark=mark_target5 in=delta_in5 out=delta_out5 all=delta_all5',
      'The two prefixes use a common heterodyne block. Post compares the actual posterior projections. The next four columns use a linear update from zero followed by four nonlinear updates. Overlap uses the exact conditional mean on the remaining group. In, out and all compare the same two trajectories before sign minimization.')
table('True spectral initialization on the three row classes',g['linear'],
      'q dark dGoal=dark_target click cGoal=click_target unread uGoal=unread_target sumErr=total_error res=rlin scaled=rlin_scaled identity=err@max',
      'Settings are α, ν, f and m. The three entries are fractions of total initial field energy on measured dark, clicked and unread sites. SumErr is their mean total absolute difference from the three limiting fractions. Res is the norm of the linear fixed-point residual divided by the field norm, and scaled multiplies by √m. Identity is the largest normalized error in the exact linear residual identity of I.3. These quantities are invariant under the rotations in H.1.')
table('True pilots from a number-sector draw',g['photon'],
      'v=q5 energy=energy5 marked=mark5 goal=mark_target5 G=G5 res=raw_res dist onemove mass=pilot_vmass traceErr=trace_err@max',
      'Settings are α, ν, m. These records come from the full physical number and mask law by sequential deletion. The main pilot uses f=0.9 and five nonlinear steps. G tests exp(−|w|²/q) with target 1/2. Res is the normalized unreduced full equation norm. Dist compares to f=0.8 up to sign and onemove flips the first bit. TraceErr is the maximum relative sequential normalization drift.')
table('F11 damped solve on true records',g['photon'],
      'N=steps@n reached nz=nonzero monotoneMiss=nondecrease steps shift=root_shift solvErr=solver_error@median inv=root_inv@median worst=singleton@median',
      'Use 1/m damping on the first 48 attempts per setting. Reached means normalized residual below 10⁻⁷ within 24m iterations. Nz additionally requires root energy greater than one tenth the target. MonotoneMiss records any failure of the 1−1/(2m) decrease test. Inverse and worst-singleton statistics use reached roots, including near-zero ones.')
table('F14 on planted local branches',g['conditional'],
      'goal=target_slope slope=slope@median bad=slope_bad fdN=solve_fail@n fail=solve_fail stableN=stable_d_err@n err=stable_d_err@median gridN=grid_found@n hit=grid_found adj=grid_scale@median',
      'The finite-difference check uses the specified deterministic subsample. Err is the median absolute count derivative discrepancy among successful solves with inverse norm at most 50. GridN restricts further to slope above 0.04. Hit records successful bracketing and evaluation. Adj is the resulting absolute mismatch times m². These conditional statistics give no bound for all roots.')
table('Mask repetitions conditional on one Haar circuit',g['quenched'],
      'n=photons lost=exclusions alert p90=alert@p90 res=residual gt25=large_res p90gt=large_res@p90 solved nz=nonzero pos=nonzero_pos meanSlope=median_slope goal grid=trial_grid',
      'Settings are α, ν, m, repetitions. Each outer observation averages 32 independent masks at the same Haar frame. Alert means the spectral pair fails to straddle the limiting midpoint. Gt25 means residual above 0.25. The p90 columns are quantiles of these estimated conditional frequencies, with within-circuit sampling noise. Solved, nz and pos are fractions from a separate locally backtracked search, with pos requiring both a nontrivial solve and a positive derivative. MeanSlope averages per-circuit medians on nontrivial solutions. Grid is the mean per-circuit proportion of these solutions passing the restricted local alignment trial.')
s='\n'.join(buf)+'\n'
if args.check:
    assert not args.partial
    assert (base.parent/'numerics.md').read_text()==s
elif not args.partial:
    (base.parent/'numerics.md').write_text(s)
print('tables:',len(buf),'lines,',len(s),'characters')
