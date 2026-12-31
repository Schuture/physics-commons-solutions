/*
 * f0_headline_scan.c
 *
 * Fast exact headline-settings (N_acc=4000, Ns=12, Ntu=10, eps_cw=1e-6, identical RNG seed
 * to sd_4k_sc0.txt) f0(500) coupling, sign, mass, width, PDG-corner, NWA (Gamma->0+),
 * DHS Gamma_gg, and unconstrained-VMD reference scan on KLOE-LA, evaluating only channel 3
 * (f0(500)) while holding the unchanged non-f0(500) channels fixed at their exact
 * sd_4k_sc0.txt values (~60 s on 1 CPU core).
 *
 * All data-constrained variations fix |g_{rho sigma gamma}| from B(rho0 -> sigma gamma -> pi0 pi0 gamma)
 * via SND (hep-ex/0205068: (1.9 +0.9-0.8 +-0.4)e-5; total 4.1e-5), CMD-2 (hep-ex/0310012: 2.0e-5),
 * and PDG 2026 (M009.80: total 4.5e-5).
 *
 * Compile: gcc -O3 -Wall -Wno-unused-function -o f0_headline_scan f0_headline_scan.c -lm
 */
#define main sd_orig_main
#include "sd_1loop_fast.c"
#undef main

int main(void) {
    init_tables();
    double norm = 0.5 * pow(4.0*PI*ALPHA, 4.0) / (16.0*PI*PI);
    /* Exact non-f0(500) KLOE-LA resonance sum (pi0+eta+eta'+f0(980)+f1+f1'+a1^0+f2) from sd_4k_sc0.txt */
    const double other_ev_la = (+2.335e-5 + 8.498e-6 - 1.492e-5 - 1.904e-6 - 1.771e-5 - 3.044e-6 - 5.592e-5 + 5.849e-5);
    const double other_damu_th_la = (+0.1659 + 0.1063 - 0.0702 - 0.0109 - 0.1616 - 0.0230 - 0.3124 + 0.3819);

    int sc = 0, N_acc = 4000, N_tu = 10;
    double eps_cw = 1e-6;
    seed_rng(20261225ULL + sc*10007ULL);
    const double sqs = 1.02, cmax = cos(50*PI/180);
    double M2_min = 0.10, M2_max = 0.85;
    const int NB = 16;
    double blo = sqrt(M2_min), bhi = sqrt(M2_max);

    const double br_m1 = 1.9e-5 - hypot(0.8e-5, 0.4e-5);
    const double br_p1 = 1.9e-5 + hypot(0.9e-5, 0.4e-5);

    /* 19 variations: only 9 distinct (M,G) loop evaluations needed (the rest rescale m0!) */
    const int NV = 19;
    const char *vname[19] = {
        "base SND 1.9e-5 (0.45,0.50)",
        "SND -1sig 1.01e-5          ",
        "SND +1sig 2.88e-5          ",
        "CMD-2 2.0e-5               ",
        "SND total 4.1e-5 (upper)   ",
        "PDG total 4.5e-5 (upper)   ",
        "neg sign SND (-g, 1.9e-5)  ",
        "neg sign SND +1sig (-g)    ",
        "neg sign PDG tot (-g)      ",
        "DHS Ggg=1.37 keV (SND)     ",
        "Ggg=2.1 keV (SND)          ",
        "M=0.40, G=0.50 (SND)       ",
        "M=0.50, G=0.50 (SND)       ",
        "M=0.55, G=0.50 (SND)       ",
        "M=0.45, G=0.40 (SND)       ",
        "M=0.45, G=0.70 (SND)       ",
        "M=0.40, G=0.40 (SND)       ",
        "M=0.55, G=0.70 (SND)       ",
        "NWA (0.45, G->0+, SND)     "
    };
    double vm[19]   = {0.45,0.45,0.45,0.45,0.45,0.45,0.45,0.45,0.45,0.45,0.45, 0.40,0.50,0.55,0.45,0.45,0.40,0.55,0.45};
    double vg[19]   = {0.50,0.50,0.50,0.50,0.50,0.50,0.50,0.50,0.50,0.50,0.50, 0.50,0.50,0.50,0.40,0.70,0.40,0.70,0.005};
    double vggg[19] = {1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.37,2.1,  1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7};
    double vbr[19]  = {1.9e-5, br_m1, br_p1, 2.0e-5, 4.1e-5, 4.5e-5, 1.9e-5, br_p1, 4.5e-5, 1.9e-5, 1.9e-5,
                       1.9e-5, 1.9e-5, 1.9e-5, 1.9e-5, 1.9e-5, 1.9e-5, 1.9e-5, 1.9e-5};
    double vsgn[19] = {+1,+1,+1,+1,+1,+1,-1,-1,-1,+1,+1, +1,+1,+1,+1,+1,+1,+1,+1};
    double vgrsg[19], vcoeff[19];
    for (int iv=0; iv<NV; iv++) {
        double f1 = (vm[iv]==0.45 && vggg[iv]==1.7) ? 0.3005 : sqrt(4.0*(vggg[iv]*1e-6)/(PI*ALPHA*ALPHA*vm[iv]));
        int pm = (iv==18) ? 1 : 0;
        vgrsg[iv] = vsgn[iv] * g_rsg_from_br(vm[iv], (iv==18)?0.50:vg[iv], vbr[iv], pm);
        vcoeff[iv] = (f1 / vm[iv]) * vgrsg[iv];
    }
    const double g_vmd_ref = (0.3005 / 0.45) * G_RG;
    const double c_vmd_ref = (0.3005 / 0.45) * g_vmd_ref;

    double b_lo[16]={0}, b_ev[19][16]={{0}}, b_vmd[16]={0};
    double b_re_base[16]={0}, b_re_nwa[16]={0};
    double sum_lo=0, sum_ev[19]={0}, sum_vmd=0, sum_re_base=0, sum_re_nwa=0;
    int n_try=0, n_acc=0;
    while (n_acc < N_acc) {
        vec4 km, kp, pp, pm, q3;
        double wt = sample_ps3(sqs, M2_min, M2_max, cmax, 0, &km, &kp, &pp, &pm, &q3);
        n_try++;
        if (!pass_cuts(sc, pp, pm, q3)) continue;
        n_acc++;
        mat4 Wi[4], Wf[4], Wis[4], Wfs[4]; double m2i,m2f,m2if,d1,d2,d3;
        build_born_W(km,kp,pp,pm,q3,Wi,Wf,&m2i,&m2f,&m2if);
        build_born_W(kp,km,pp,pm,q3,Wis,Wfs,&d1,&d2,&d3);
        double xlo = wt*(m2i+m2f+m2if);
        sum_lo += xlo;
        vec4 Q = add4(km, kp), P = sub4(Q, q3);
        double Mpp = sqrt(dot4(P,P));
        int ib = (int)((Mpp - blo)/(bhi - blo)*NB);
        if (ib>=0 && ib<NB) b_lo[ib] += xlo;

        cvec4 Jlo; { cvec4 jr=rho_current(pp,pm); for(int i=0;i<4;i++) Jlo.v[i]=GM[i]*jr.v[i]; }
        cplx E1[4][4][4], E2[4][4];
        build_E1_V1(1, neg4(q3), E1);
        build_E2_V2(1, neg4(P), Jlo, E2);
        lin3_form Fti, Fui;
        build_lin3_form(-I, E1, E2, Wi,  &Fti);
        build_lin3_form(-I, E1, E2, Wis, &Fui);
        lin3_ctx cti={&Fti,km,Q}, cui={&Fui,kp,Q};

        cplx m0;
        eval_tu_f0_unit(&cti,NULL,&cui,NULL, vm[0], vg[0], km,kp,Q,q3, N_tu, eps_cw, &m0, NULL);
        {
            double xv = wt * (-norm * c_vmd_ref * cimag(m0));
            sum_vmd += xv;
            if (ib>=0 && ib<NB) b_vmd[ib] += xv;
        }
        for (int iv=0; iv<NV; iv++) {
            cplx mv;
            if (iv <= 10) mv = m0;
            else {
                int nt = (iv==18) ? 14 : N_tu;
                eval_tu_f0_unit(&cti,NULL,&cui,NULL, vm[iv], vg[iv], km,kp,Q,q3, nt, eps_cw, &mv, NULL);
            }
            double xv = wt * (-norm * vcoeff[iv] * cimag(mv));
            sum_ev[iv] += xv;
            if (ib>=0 && ib<NB) b_ev[iv][ib] += xv;
            if (iv == 0) {
                double x90 = wt * (-norm * vcoeff[0] * creal(mv));
                sum_re_base += x90;
                if (ib>=0 && ib<NB) b_re_base[ib] += x90;
            } else if (iv == 18) {
                double x90 = wt * (-norm * vcoeff[18] * creal(mv));
                sum_re_nwa += x90;
                if (ib>=0 && ib<NB) b_re_nwa[ib] += x90;
            }
        }
    }
    double sig_lo = sum_lo / n_try;
    printf("=== HEADLINE KLOE-LA DATA-CONSTRAINED f0(500) SCAN (N_acc=4000, Ns=12, Ntu=10, eps=1e-6, LO=%.5f nb) ===\n", sig_lo);
    printf("  Non-f0(500) SUM(P+f0(980)+A+T) = %+.4e | d_amu_ext(other) = %+.4f x 10^-11\n", other_ev_la, -other_damu_th_la);
    printf("  %-27s | %8s |    f0(500)   |  SUM P+S+A+T | d_amu_ext(f0) | d_amu_ext(SUM)\n", "Variation", "g_rsg");
    for (int iv=0; iv<NV; iv++) {
        double ev = (sum_ev[iv]/n_try)/sig_lo;
        double damu_th = compute_bin_damu_th(sc, b_lo, b_ev[iv]);
        printf("  %-27s | %+8.4f | %+12.4e | %+12.4e | %+13.4f | %+14.4f\n",
               vname[iv], vgrsg[iv], ev, ev + other_ev_la, -damu_th, -(damu_th + other_damu_th_la));
    }
    {
        double ev = (sum_vmd/n_try)/sig_lo;
        double damu_th = compute_bin_damu_th(sc, b_lo, b_vmd);
        printf("  %-27s | %+8.4f | %+12.4e | %+12.4e | %+13.4f | %+14.4f\n",
               "ref: naive VMD (excluded)  ", g_vmd_ref, ev, ev + other_ev_la, -damu_th, -(damu_th + other_damu_th_la));
    }
    /* Complex-phase scan g_{rho sigma gamma} = |g| exp(i phi) at SND 1.9e-5 (exact quadrature from Re & Im of loop):
     * Im(exp(i phi) * m) = cos(phi) * Im(m) + sin(phi) * Re(m). */
    printf("\n=== COMPLEX PHASE SCAN g_rsg = |g_rsg| exp(i phi) AT SND 1.9e-5 (N_acc=4000) ===\n");
    const double phis[6] = {0.0, 49.7, 90.0, -49.7, -90.0, 180.0};
    for (int kp = 0; kp < 2; kp++) {
        int iv = (kp == 0) ? 0 : 18;
        const char *plbl = (kp == 0) ? "const-W BW (0.45,0.50) SND" : "NWA (0.45,G->0+) SND";
        double d0 = (sum_ev[iv]/n_try)/sig_lo;
        double d90 = ((kp==0 ? sum_re_base : sum_re_nwa)/n_try)/sig_lo;
        double a0 = -compute_bin_damu_th(sc, b_lo, b_ev[iv]);
        double a90 = -compute_bin_damu_th(sc, b_lo, kp==0 ? b_re_base : b_re_nwa);
        double damp = hypot(d0, d90), ph_neg = atan2(-d90, -d0)*180.0/PI;
        double aamp = hypot(a0, a90), aph_pos = atan2(a90, a0)*180.0/PI;
        printf("  [%s] d_f0(0)=%+.4e, d_f0(+90)=%+.4e => max|d_f0|=%.4e (most neg at phi=%+.1f deg)\n",
               plbl, d0, d90, damp, ph_neg);
        printf("  [%s] amu_f0(0)=%+.4f, amu_f0(+90)=%+.4f => max|amu_f0|=%.4f x10^-11 (most pos at phi=%+.1f deg)\n",
               plbl, a0, a90, aamp, aph_pos);
        for (int ip = 0; ip < 6; ip++) {
            double c = cos(phis[ip]*PI/180.0), s = sin(phis[ip]*PI/180.0);
            double df = d0*c + d90*s;
            double af = a0*c + a90*s;
            printf("    phi=%+6.1f deg | f0=%+12.4e | SUM=%+12.4e | d_amu_ext(f0)=%+8.4f | d_amu_ext(SUM)=%+8.4f\n",
                   phis[ip], df, df + other_ev_la, af, af - other_damu_th_la);
        }
    }
    return 0;
}
