
#include <math.h>
#include <complex.h>

extern void eval_L_yennie(double k0E, double kz, int nx, const double *xs, const double *wxs,
                          int nz, const double *zs, const double *wzs,
                          double *out_sig, double *out_lam, double *out_xi);
extern void eval_L_feynman(double k0E, double kz, double lam2, int nx, const double *xs, const double *wxs,
                           int nz, const double *zs, const double *wzs,
                           double *out_sig, double *out_lam, double *out_xi);

static double I1_exact(double q2) {
  if (q2 < 1e-3) {
    double s = 0.0, term = 0.25;
    for (int n = 0; n < 20; n++) {
      double b1 = 1.0/3.0, b2 = 1.0/5.0;
      for (int k = 1; k <= n; k++) { b1 *= (double)k/(k+1.5); b2 *= (double)k/(k+2.5); }
      s += term*(b1 - b2/3.0); term *= -0.25*q2;
    }
    return s;
  }
  double a = sqrt(1.0 + 4.0/q2);
  double L = (q2 > 1e3) ? (log(a + 1.0) + 0.5*log(q2/4.0)) : (0.5*log1p(2.0/(a - 1.0)));
  return (-8.0/9.0 + a*a/3.0 + a*(1.0 - a*a/3.0)*L) / q2;
}

// Hybrid singularity-free angular integral callback for covariant contractions
static inline void eval_point_vp(double kE, double c, double s, double wt,
                                 int nx, const double *xs, const double *wxs,
                                 int nz, const double *zs, const double *wzs,
                                 double *as, double *al, double *ax) {
  double kE2 = kE*kE, c2 = c*c, s2 = s*s;
  double den = kE2 + 4.0*c2;
  // Exact covariant components of H_{mu nu} (FL_H = -4/den, FT_H = +4 c^2/den):
  //   H00 = s^2 * FL_H, H11 = H22 = FT_H, H33 = -c^2 * FL_H, H03 = -i s c FL_H
  // Contraction L^{mu nu} H_{mu nu} = L00 H00 + 2 L11 H11 + L33 H33 - 2 L03_im * (-s c FL_H)
  // Check signs! eta^{00}=1, eta^{33}=-1 => 2*eta^{00}*eta^{33}*L03*H03 = -2*(i L03_im)*(-i s c FL_H) = -2*L03_im*s*c*FL_H!
  // Let's verify using L00=s^2 FL, L33=-c^2 FL, L03_im=-s c FL:
  //   s^4 FL FL_H + c^4 FL FL_H - 2*(-s c FL)*s*c*FL_H = (s^4 + c^4 + 2 s^2 c^2) FL FL_H = FL FL_H! EXACT!
  double FL_H = -4.0 / den, FT_H = 4.0 * c2 / den;
  double H00 = s2 * FL_H, H11 = FT_H, H33 = -c2 * FL_H, H03_im = -s * c * FL_H;
  double os[4], ol[4], ox[4];
  eval_L_yennie(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, os, ol, ox);
  *as += wt * (os[0]*H00 + 2.0*os[1]*H11 + os[2]*H33 + 2.0*os[3]*H03_im);
  *al += wt * (ol[0]*H00 + 2.0*ol[1]*H11 + ol[2]*H33 + 2.0*ol[3]*H03_im);
  *ax += wt * (ox[0]*H00 + 2.0*ox[1]*H11 + ox[2]*H33 + 2.0*ox[3]*H03_im);
}

void vp_covariant(int nk, const double *ks, const double *wlnk,
                  int nt, const double *ut, const double *wt_base,
                  int nx, const double *xs, const double *wxs,
                  int nz, const double *zs, const double *wzs,
                  double *out_s, double *out_l, double *out_x) {
  double s_acc=0, l_acc=0, x_acc=0;
  for (int i = 0; i < nk; i++) {
    double kE = ks[i], kE2 = kE*kE;
    double fk = wlnk[i] * (2.0 * kE2 * I1_exact(kE2));
    double as=0, al=0, ax=0;
    double c_mid = 5.0*kE; if (c_mid > 0.5) c_mid = 0.5;
    double psimax = atan(2.0*c_mid/kE);
    for (int j = 0; j < nt; j++) {
      double psi = psimax*ut[j], wp = psimax*wt_base[j];
      double c = 0.5*kE*tan(psi), s = sqrt(1.0 - c*c);
      double wt = s * (kE2 + 4.0*c*c)/(2.0*kE) * wp;
      eval_point_vp(kE, c, s, wt, nx, xs, wxs, nz, zs, wzs, &as, &al, &ax);
    }
    if (c_mid < 0.5) {
      double ce[8]; int nc=0; ce[nc++]=c_mid;
      double cur=c_mid; while (cur*8.0 < 0.5) { cur*=8.0; ce[nc++]=cur; } ce[nc++]=0.5;
      for (int e=0; e<nc-1; e++) {
        double la=log(ce[e]), lb=log(ce[e+1]), dl=lb-la;
        for (int j=0; j<nt; j++) {
          double c=exp(la+dl*ut[j]), s=sqrt(1.0-c*c), wt=s*c*dl*wt_base[j];
          eval_point_vp(kE, c, s, wt, nx, xs, wxs, nz, zs, wzs, &as, &al, &ax);
        }
      }
    }
    double th_max = M_PI / 3.0;
    for (int j = 0; j < nt; j++) {
      double th = th_max*ut[j], c=cos(th), s=sin(th), wt=s*s*th_max*wt_base[j];
      eval_point_vp(kE, c, s, wt, nx, xs, wxs, nz, zs, wzs, &as, &al, &ax);
    }
    s_acc += fk*as; l_acc += fk*al; x_acc += fk*ax;
  }
  double pref = -1.0 / (4.0 * M_PI);
  *out_s = pref*s_acc; *out_l = pref*l_acc; *out_x = pref*x_acc;
}

static inline void eval_point_set6(double kE, double c, double s, double wt,
                                   int use_feyn, double lam2,
                                   int nx, const double *xs, const double *wxs,
                                   int nz, const double *zs, const double *wzs,
                                   double *tot, double *mat9) {
  double os[4], ol[4], ox[4];
  if (use_feyn)
    eval_L_feynman(kE*c, kE*s, lam2, nx, xs, wxs, nz, zs, wzs, os, ol, ox);
  else
    eval_L_yennie(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, os, ol, ox);
  double *v[3] = {os, ol, ox};
  double lt[4];
  for (int m=0; m<4; m++) lt[m] = os[m] + ol[m] + ox[m];
  // Exact covariant contraction: L00^2 + 2 L11^2 + L33^2 + 2 L03_im^2
  // (since eta^{00} eta^{33} = -1 and L03 = i*L03_im => 2*(-1)*(i*L03_im)^2 = +2*L03_im^2)
  *tot += wt * (lt[0]*lt[0] + 2.0*lt[1]*lt[1] + lt[2]*lt[2] + 2.0*lt[3]*lt[3]);
  for (int a=0; a<3; a++)
    for (int b=0; b<3; b++)
      mat9[3*a+b] += wt * (v[a][0]*v[b][0] + 2.0*v[a][1]*v[b][1] + v[a][2]*v[b][2] + 2.0*v[a][3]*v[b][3]);
}

void set6_covariant(int nk, const double *ks, const double *wlnk,
                    int nt, const double *ut, const double *wt_base,
                    int nx, const double *xs, const double *wxs,
                    int nz, const double *zs, const double *wzs,
                    int use_feyn, double lam2,
                    double *out_tot, double *out_mat9) {
  double tot=0, mat[9]={0};
  for (int i=0; i<nk; i++) {
    double kE=ks[i], kE2=kE*kE, wlk=wlnk[i];
    double at=0, am[9]={0};
    double c_mid = 5.0*kE; if (c_mid > 0.5) c_mid = 0.5;
    double psimax = atan(2.0*c_mid/kE);
    for (int j=0; j<nt; j++) {
      double psi=psimax*ut[j], wp=psimax*wt_base[j];
      double c=0.5*kE*tan(psi), s=sqrt(1.0-c*c);
      double wt = s*(kE2+4.0*c*c)/(2.0*kE)*wp;
      eval_point_set6(kE, c, s, wt, use_feyn, lam2, nx, xs, wxs, nz, zs, wzs, &at, am);
    }
    if (c_mid < 0.5) {
      double ce[8]; int nc=0; ce[nc++]=c_mid;
      double cur=c_mid; while (cur*8.0 < 0.5) { cur*=8.0; ce[nc++]=cur; } ce[nc++]=0.5;
      for (int e=0; e<nc-1; e++) {
        double la=log(ce[e]), lb=log(ce[e+1]), dl=lb-la;
        for (int j=0; j<nt; j++) {
          double c=exp(la+dl*ut[j]), s=sqrt(1.0-c*c), wt=s*c*dl*wt_base[j];
          eval_point_set6(kE, c, s, wt, use_feyn, lam2, nx, xs, wxs, nz, zs, wzs, &at, am);
        }
      }
    }
    double th_max = M_PI / 3.0;
    for (int j=0; j<nt; j++) {
      double th=th_max*ut[j], c=cos(th), s=sin(th), wt=s*s*th_max*wt_base[j];
      eval_point_set6(kE, c, s, wt, use_feyn, lam2, nx, xs, wxs, nz, zs, wzs, &at, am);
    }
    tot += wlk * at;
    for (int m=0; m<9; m++) mat[m] += wlk * am[m];
  }
  double pref = -1.0 / (32.0 * M_PI);
  *out_tot = pref * tot;
  for (int m=0; m<9; m++) out_mat9[m] = pref * mat[m];
}
