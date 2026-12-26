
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

static void eval_LI_LII_9801384(double q2, double c,
                                int nx, const double *xs, const double *wxs,
                                int nz, const double *zs, const double *wzs,
                                double *out_LI, double *out_LII) {
  double c2 = c*c, s2 = 1.0 - c2;
  double LI = 0.0, LII = 0.0;
  for (int i = 0; i < nx; i++) {
    double x = xs[i], wx = wxs[i], x2 = x*x, omx = 1.0 - x, lx = log(x);
    for (int j = 0; j < nz; j++) {
      double z = zs[j], y = x*z, w = wx*x*wzs[j];
      double omy = 1.0 - y, omy2 = omy*omy, omy3 = omy2*omy;
      double a2 = x2 / (y*omy), b = omx/omy, b2 = b*b;
      double qpa = q2 + a2, qpa2 = qpa*qpa;
      double D = qpa2 + 4.0*b2*q2*c2, D2 = D*D, D3 = D2*D;
      double c1  = 16.0/(y*omy3)*(omx*(x-3.0*y) - 2.0*y*lx);
      double c2f =  4.0/(y*omy3)*(-omx*(x-y-2.0*y*z) + 2.0*(x-4.0*y+4.0*y*z)*lx);
      double c3  =  1.0/(y*omy2)*(1.0-6.0*x-2.0*x2 - z*(26.0-6.0*z-37.0*x-2.0*x2+12.0*x*y+16.0*lx));
      double c4  =  1.0/(y*omy2)*(2.0*x-4.0*x2-5.0*y+7.0*x*y);
      double c5  =  1.0/(y*omy2)*(6.0*x-3.0*x2-8.0*y+2.0*x*y);
      double c6  = -b2*(1.0-z)/x;
      double c7  =  2.0*omx/x;
      LI  += w*(qpa*(qpa2-12.0*b2*q2*c2)/D3*(c1*q2*s2 + c2f*q2*q2)
              - (qpa2-4.0*b2*q2*c2)/D2*c3*q2
              + qpa*4.0*b*q2*c2/D2*2.0*c4);
      LII += w*(qpa*4.0*b/D2*c5*q2
              - (qpa2-4.0*b2*q2*c2)/D2*2.0*c6*q2
              + 2.0*b/D*c7*q2);
    }
  }
  *out_LI = LI; *out_LII = LII;
}

double hfs_dE1(int nq, const double *qs, const double *wlnk) {
  double acc = 0.0;
  for (int i = 0; i < nq; i++) {
    double q = qs[i], q2 = q*q, q3 = q2*q, q4 = q2*q2;
    double sq = sqrt(q2 + 4.0);
    double fp = (16.0 + 2.0*q2 + q4 - q3*sq) / (4.0*q3*sq);
    double I1 = I1_exact(q2);
    acc += wlnk[i] * (2.0*q2) * fp * q4 * I1 * I1;
  }
  return 3.0 * acc;
}

void hfs_dE3_dE6_hybrid(int nq, const double *qs, const double *wlnk,
                        int nt, const double *ut, const double *wt_b,
                        int nx, const double *xs, const double *wxs,
                        int nz, const double *zs, const double *wzs,
                        double *out_dE3, double *out_dE6) {
  double s3 = 0.0, s6 = 0.0;
  for (int i = 0; i < nq; i++) {
    double q = qs[i], q2 = q*q, dq2 = wlnk[i] * (2.0*q2);
    double I1 = I1_exact(q2);
    double a3 = 0.0, a6 = 0.0;
    double c_mid = 5.0*q; if (c_mid > 0.5) c_mid = 0.5;
    double psimax = atan(2.0*c_mid/q);
    // Lambda macro for accumulating one angle point (wt includes factor 2 for [0,pi]!)
    #define ACC_HFS(c_val, wt_val) do { \
      double c2 = (c_val)*(c_val), LI, LII; \
      eval_LI_LII_9801384(q2, (c_val), nx, xs, wxs, nz, zs, wzs, &LI, &LII); \
      double Lskel = 1.0/(q2 + 4.0*c2), LA = 2.0*Lskel; \
      double tLI = LI + LA, tLII = LII - LA; \
      a3 += (wt_val)*Lskel*((2.0+c2)*tLI - 3.0*c2*tLII); \
      a6 += (wt_val)*((2.0+c2)*(LI*LI + 2.0*LA*LI) \
                     - 6.0*c2*(LI*LII + LA*LII - LA*LI) \
                     + c2*(1.0+2.0*c2)*(LII*LII - 2.0*LA*LII)); \
    } while(0)
    for (int j = 0; j < nt; j++) {
      double psi = psimax*ut[j], c = 0.5*q*tan(psi), s = sqrt(1.0-c*c);
      double wt = 2.0 * s * (q2+4.0*c*c)/(2.0*q) * psimax * wt_b[j];
      ACC_HFS(c, wt);
    }
    if (c_mid < 0.5) {
      double ce[8]; int nc=0; ce[nc++]=c_mid;
      double cur=c_mid; while (cur*8.0 < 0.5) { cur*=8.0; ce[nc++]=cur; } ce[nc++]=0.5;
      for (int e=0; e<nc-1; e++) {
        double la=log(ce[e]), lb=log(ce[e+1]), dl=lb-la;
        for (int j=0; j<nt; j++) {
          double c=exp(la+dl*ut[j]), s=sqrt(1.0-c*c), wt=2.0*s*c*dl*wt_b[j];
          ACC_HFS(c, wt);
        }
      }
    }
    double th_max = M_PI/3.0;
    for (int j = 0; j < nt; j++) {
      double th=th_max*ut[j], c=cos(th), s=sin(th), wt=2.0*s*s*th_max*wt_b[j];
      ACC_HFS(c, wt);
    }
    #undef ACC_HFS
    s3 += dq2 * q2 * I1 * a3;
    s6 += dq2 * a6;
  }
  *out_dE3 = (4.0/M_PI)*s3;
  *out_dE6 = (1.0/(4.0*M_PI))*s6 + 9.0/16.0;
}

extern void vp_covariant(int nk, const double *ks, const double *wlnk,
                         int nt, const double *ut, const double *wt_base,
                         int nx, const double *xs, const double *wxs,
                         int nz, const double *zs, const double *wzs,
                         double *out_s, double *out_l, double *out_x);
extern void set6_covariant(int nk, const double *ks, const double *wlnk,
                           int nt, const double *ut, const double *wt_base,
                           int nx, const double *xs, const double *wxs,
                           int nz, const double *zs, const double *wzs,
                           int use_feyn, double lam2,
                           double *out_tot, double *out_mat9);
