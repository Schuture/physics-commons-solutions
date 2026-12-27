/*
 * f0_headline_scan.c
 *
 * Fast exact headline-settings (N_acc=4000, Ns=12, Ntu=10, eps_cw=1e-6, identical RNG seed
 * to sd_4k_sc0.txt) f0(500) mass, width, PDG-corner, NWA (Gamma->0+), and DHS Gamma_gg scan
 * on KLOE-LA, evaluating only channel 3 (f0(500)) while holding the unchanged non-f0(500)
 * channels fixed at their exact sd_4k_sc0.txt values (~60 s on 1 CPU core).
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

    const int NV = 10;
    const char *vname[10] = {
        "baseline (0.45,0.50,1.7)",
        "M=0.40, G=0.50, 1.7keV  ",
        "M=0.50, G=0.50, 1.7keV  ",
        "M=0.55, G=0.50, 1.7keV  ",
        "M=0.45, G=0.40, 1.7keV  ",
        "M=0.45, G=0.70, 1.7keV  ",
        "M=0.40, G=0.40, 1.7keV  ",
        "M=0.55, G=0.70, 1.7keV  ",
        "NWA (0.45, G->0+, 1.7)  ",
        "DHS (0.45,0.50,1.37keV) "
    };
    double vm[10] = {0.45, 0.40, 0.50, 0.55, 0.45, 0.45, 0.40, 0.55, 0.45, 0.45};
    double vg[10] = {0.50, 0.50, 0.50, 0.50, 0.40, 0.70, 0.40, 0.70, 0.005, 0.50};
    double vggg[10] = {1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.37};
    double vcoeff[10];
    for (int iv=0; iv<NV; iv++) {
        double f1 = (iv==0) ? 0.3005 : sqrt(4.0*(vggg[iv]*1e-6)/(PI*ALPHA*ALPHA*vm[iv]));
        vcoeff[iv] = (f1/vm[iv])*(f1*G_RG/vm[iv]);
    }

    double b_lo[16]={0}, b_ev[10][16]={{0}};
    double sum_lo=0, sum_ev[10]={0};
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
        for (int iv=0; iv<NV; iv++) {
            cplx mv;
            if (iv==0 || iv==9) mv = m0;
            else {
                int nt = (iv==8) ? 14 : N_tu;
                eval_tu_f0_unit(&cti,NULL,&cui,NULL, vm[iv], vg[iv], km,kp,Q,q3, nt, eps_cw, &mv, NULL);
            }
            double xv = wt * (-norm * vcoeff[iv] * cimag(mv));
            sum_ev[iv] += xv;
            if (ib>=0 && ib<NB) b_ev[iv][ib] += xv;
        }
    }
    double sig_lo = sum_lo / n_try;
    printf("=== HEADLINE KLOE-LA f0(500) SCAN (N_acc=4000, Ns=12, Ntu=10, eps=1e-6, LO=%.5f nb) ===\n", sig_lo);
    printf("  Non-f0(500) SUM(P+f0(980)+A+T) = %+.4e | d_amu_ext(other) = %+.4f x 10^-11\n", other_ev_la, -other_damu_th_la);
    printf("  %-24s |    f0(500)   |  SUM P+S+A+T | d_amu_ext(f0) | d_amu_ext(SUM)\n", "Variation");
    for (int iv=0; iv<NV; iv++) {
        double ev = (sum_ev[iv]/n_try)/sig_lo;
        double damu_th = compute_bin_damu_th(sc, b_lo, b_ev[iv]);
        printf("  %-24s | %+12.4e | %+12.4e | %+13.4f | %+14.4f\n",
               vname[iv], ev, ev + other_ev_la, -damu_th, -(damu_th + other_damu_th_la));
    }
    return 0;
}
