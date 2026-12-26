
#include <math.h>
#include <complex.h>

void eval_yennie_00_11(double k0E, double kz,
                       int nx, const double *xs, const double *wxs,
                       int nz, const double *zs, const double *wzs,
                       double *sig2, double *lam2, double *xi2) {
  double kE2 = k0E*k0E + kz*kz;
  double complex invP = 1.0 / (-kE2 - 2.0*I*k0E);
  double complex s00 = 0.0, s11 = 0.0;
  for (int i = 0; i < nx; i++) {
    double x = xs[i], w = wxs[i];
    double complex d1 = x + kE2*(1.0-x) + 2.0*I*k0E*(1.0-x);
    double complex f = (-3.0*x / d1) * (1.0 - I*k0E);
    s00 += w * f;
    s11 += w * f;
  }
  sig2[0] = 2.0 * creal(s00);
  sig2[1] = 2.0 * creal(s11);

  double complex l00 = 0.0, l11 = 0.0, x00 = 0.0, x11 = 0.0;
  for (int i = 0; i < nx; i++) {
    double x = xs[i], wx = wxs[i];
    double omx = 1.0 - x;
    for (int j = 0; j < nz; j++) {
      double z = zs[j], w = wx * wzs[j];
      double Dr = x + kE2*z*(1.0 - x*z);
      double Di = 2.0*k0E*omx*z;
      double complex invD = 1.0 / (Dr + I*Di);
      double complex invD2 = invD * invD;
      double complex invD3 = invD2 * invD;
      double wt = x * (1.0 - z);
      l00 += w * (invP * ( ((-3*Di*k0E*x + 6*Di*k0E - 6*Dr*x + 12*Dr - 6*(k0E*k0E)*(x*x)*(z*z) - 6*(k0E*k0E)*(x*x)*z + 6*(k0E*k0E)*x*z + 12*(k0E*k0E)*x - 12*(k0E*k0E) + 2*(kz*kz)*(x*x)*(z*z) - 4*(kz*kz)*(x*x)*z + 4*(kz*kz)*x*z - 2*(kz*kz)*x - 6*(kz*kz) + 6*(x*x) - 12*x)+I*(-6*Di*x + 12*Di + 3*Dr*k0E*x - 6*Dr*k0E + 3*(k0E*k0E*k0E)*(x*x)*(z*z) - 6*(k0E*k0E*k0E)*x*z + 3*(k0E*k0E*k0E) + 3*k0E*(kz*kz)*(x*x)*(z*z) - 6*k0E*(kz*kz)*x*z + 3*k0E*(kz*kz) - 12*k0E*(x*x)*z - 3*k0E*(x*x) - 12*k0E*x*z + 30*k0E*x - 12*k0E))*invD + ((-4*(k0E*k0E)*(kz*kz)*(x*x)*(z*z) + 4*(k0E*k0E)*(kz*kz)*x*(z*z) - 4*(kz*kz*kz*kz)*(x*x)*(z*z) + 4*(kz*kz*kz*kz)*x*(z*z) - 16*(kz*kz)*(x*x)*(z*z) + 16*(kz*kz)*(x*x)*z + 16*(kz*kz)*x*(z*z) - 16*(kz*kz)*x*z)+I*(-8*k0E*(kz*kz)*(x*x)*z + 8*k0E*(kz*kz)*x*z))*invD2 ));
      l11 += w * (invP * ( ((-3*Di*k0E*x + 6*Di*k0E + 2*(k0E*k0E)*(x*x)*z - 2*(k0E*k0E)*x*z + 8*(k0E*k0E)*x - 6*(k0E*k0E) - 2*(kz*kz)*x)+I*(3*Dr*k0E*x - 6*Dr*k0E - (k0E*k0E*k0E)*(x*x)*(z*z) - 2*(k0E*k0E*k0E)*x*z + 3*(k0E*k0E*k0E) - k0E*(kz*kz)*(x*x)*(z*z) - 2*k0E*(kz*kz)*x*z + 3*k0E*(kz*kz) + k0E*(x*x) - 2*k0E*x))*invD + ((-4*(k0E*k0E)*(kz*kz)*(x*x)*(z*z) + 4*(k0E*k0E)*(kz*kz)*x*(z*z) - 4*(kz*kz*kz*kz)*(x*x)*(z*z) + 4*(kz*kz*kz*kz)*x*(z*z))+I*(-8*k0E*(kz*kz)*(x*x)*z + 8*k0E*(kz*kz)*x*z))*invD2 ));
      x00 += w * (wt * ( ((12*x - 18)+I*(-12*k0E*x*z + 6*k0E))*invD + ((-18*(k0E*k0E)*x*(z*z) + 12*(k0E*k0E)*z + 8*(kz*kz)*(x*x)*(z*z) - 6*(kz*kz)*x*(z*z) - 4*(kz*kz)*x*z - 4*(kz*kz)*z + 6*x)+I*(-8*k0E*(kz*kz)*(x*x)*(z*z*z) + 8*k0E*(kz*kz)*x*(z*z) - 24*k0E*x*z + 24*k0E*z))*invD2 + ((-16*(kz*kz)*(x*x)*(z*z) + 48*(kz*kz)*x*(z*z) - 32*(kz*kz)*(z*z))+I*(16*k0E*(kz*kz)*(x*x)*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z) + 16*k0E*(kz*kz)*(z*z)))*invD3 ));
      x11 += w * (wt * ( ((4*x - 2)+I*(-4*k0E*x*z + 6*k0E))*invD + ((-6*(k0E*k0E)*x*(z*z) + 12*(k0E*k0E)*z - 2*(kz*kz)*x*(z*z) + 4*(kz*kz)*x*z + 4*(kz*kz)*z - 6*x)+I*(0))*invD2 + ((-16*(kz*kz)*(x*x)*(z*z) + 16*(kz*kz)*x*(z*z))+I*(16*k0E*(kz*kz)*(x*x)*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z) + 16*k0E*(kz*kz)*(z*z)))*invD3 ));
    }
  }
  lam2[0] = 4.0 * creal(l00);
  lam2[1] = 4.0 * creal(l11);
  xi2[0]  = 2.0 * creal(x00);
  xi2[1]  = 2.0 * creal(x11);
}

void eval_feynman_00_11(double k0E, double kz, double lam2_ph,
                        int nx, const double *xs, const double *wxs,
                        int nz, const double *zs, const double *wzs,
                        double *sig2, double *lam2, double *xi2) {
  double kE2 = k0E*k0E + kz*kz;
  double complex k0 = I*k0E;
  double complex invP = 1.0 / (-kE2 - 2.0*k0);
  double complex invP2 = invP * invP;
  double complex s00=0.0, s11=0.0, l00=0.0, l11=0.0, x00=0.0, x11=0.0;
  for (int i = 0; i < nx; i++) {
    double x = xs[i], w = wxs[i];
    double D0 = x*x + (1.0-x)*lam2_ph;
    double complex DS = D0 + x*(1.0-x)*(2.0*k0 + kE2);
    double complex lg = clog(D0 / DS);
    double complex cI = 4.0*lg + 4.0*x*(1.0-x*x)/D0;
    double complex cQ = -2.0*(1.0-x)*lg - 4.0*x*(1.0-x*x)/D0;
    s00 += w * invP2 * (cI*((-(k0E*k0E) - (kz*kz) + 4)+I*(-4*k0E)) + cQ*((-5*(k0E*k0E) - 3*(kz*kz) + 4)+I*((k0E*k0E*k0E) + k0E*(kz*kz) - 8*k0E)));
    s11 += w * invP2 * (cI*(((k0E*k0E) + (kz*kz))+I*(0)) + cQ*((-(k0E*k0E) + (kz*kz))+I*((k0E*k0E*k0E) + k0E*(kz*kz))));
  }
  for (int i = 0; i < nx; i++) {
    double x = xs[i], wx = wxs[i];
    double D0 = x*x + (1.0-x)*lam2_ph;
    double dSig_x = 2.0*(1.0-x)*log(D0) + 2.0*(1.0-x) + 4.0*x*(1.0-x*x)/D0;
    for (int j = 0; j < nz; j++) {
      double z = zs[j], w = wx * wzs[j];
      double complex DV = D0 + 2.0*x*(1.0-x)*z*k0 + x*z*(1.0-x*z)*kE2;
      double complex c_gam = -2.0*x*(clog(DV) + 2.0) + dSig_x;
      double complex m_x_DV = -x / DV;
      double wt = x*x*(1.0-z);
      double complex fC = wt / (DV * DV);
      double complex fQ = -wt / (2.0 * DV);
      l00 += w * invP * (c_gam*((2)+I*(-k0E)) + m_x_DV*((4*(k0E*k0E)*(x*x)*(z*z) + 4*(k0E*k0E)*(x*x)*z - 2*(k0E*k0E)*x - 2*(k0E*k0E) - 4*(kz*kz)*(x*x)*(z*z) + 4*(kz*kz)*(x*x)*z - 2*(kz*kz)*x + 2*(kz*kz) - 4*(x*x) - 8*x + 8)+I*(-2*(k0E*k0E*k0E)*(x*x)*(z*z) + 2*(k0E*k0E*k0E)*x*z - 2*k0E*(kz*kz)*(x*x)*(z*z) + 2*k0E*(kz*kz)*x*z + 8*k0E*(x*x)*z + 2*k0E*(x*x) + 8*k0E*x*z - 8*k0E)));
      l11 += w * invP * (c_gam*((0)+I*(-k0E)) + m_x_DV*((-4*(k0E*k0E)*(x*x)*z + 4*(k0E*k0E)*x*z + 2*(k0E*k0E)*x - 2*(k0E*k0E) - 2*(kz*kz)*x + 2*(kz*kz))+I*(2*(k0E*k0E*k0E)*(x*x)*(z*z) - 2*(k0E*k0E*k0E)*x*z + 2*k0E*(kz*kz)*(x*x)*(z*z) - 2*k0E*(kz*kz)*x*z - 2*k0E*(x*x) + 4*k0E*x)));
      x00 += w * (fC*((-6*(k0E*k0E)*(x*x*x)*(z*z) - 6*(k0E*k0E)*(x*x)*(z*z) + 4*(k0E*k0E)*(x*x)*z + 4*(k0E*k0E)*x*z + 6*(kz*kz)*(x*x*x)*(z*z) - 2*(kz*kz)*(x*x)*(z*z) - 4*(kz*kz)*(x*x)*z - 4*(kz*kz)*x*z + 2*(x*x*x) + 6*(x*x) - 12*x + 8)+I*(2*(k0E*k0E*k0E)*(x*x*x)*(z*z*z) - 2*(k0E*k0E*k0E)*(x*x)*(z*z) - 6*k0E*(kz*kz)*(x*x*x)*(z*z*z) + 6*k0E*(kz*kz)*(x*x)*(z*z) - 6*k0E*(x*x*x)*z - 12*k0E*(x*x)*z + 2*k0E*(x*x) + 12*k0E*x*z + 4*k0E*x - 4*k0E)) + fQ*((12 - 12*x)+I*(12*k0E*x*z - 4*k0E)));
      x11 += w * (fC*((-6*(k0E*k0E)*(x*x*x)*(z*z) + 2*(k0E*k0E)*(x*x)*(z*z) + 4*(k0E*k0E)*(x*x)*z + 4*(k0E*k0E)*x*z - 2*(kz*kz)*(x*x*x)*(z*z) - 2*(kz*kz)*(x*x)*(z*z) + 4*(kz*kz)*(x*x)*z + 4*(kz*kz)*x*z + 2*(x*x*x) - 2*(x*x) - 4*x)+I*(2*(k0E*k0E*k0E)*(x*x*x)*(z*z*z) - 2*(k0E*k0E*k0E)*(x*x)*(z*z) + 2*k0E*(kz*kz)*(x*x*x)*(z*z*z) - 2*k0E*(kz*kz)*(x*x)*(z*z) - 6*k0E*(x*x*x)*z + 4*k0E*(x*x)*z + 2*k0E*(x*x) + 4*k0E*x*z + 4*k0E*x - 4*k0E)) + fQ*((4*x - 4)+I*(-4*k0E*x*z - 4*k0E)));
    }
  }
  sig2[0] = 2.0 * creal(s00);
  sig2[1] = 2.0 * creal(s11);
  lam2[0] = 4.0 * creal(l00);
  lam2[1] = 4.0 * creal(l11);
  xi2[0]  = 2.0 * creal(x00);
  xi2[1]  = 2.0 * creal(x11);
}

// Build composite mapped GL on [0,1] for small-kE or small-lam handling in C!
// Caller supplies (xs, wxs) and (zs, wzs) arrays (allows exact adaptive panels!).
void eval_f6_at_k(double kE, int nt, const double *us, const double *wus,
                  int nx, const double *xs, const double *wxs,
                  int nz, const double *zs, const double *wzs,
                  int use_feyn, double lam2_ph,
                  double *out_tot, double *out_FL2, double *out_2FT2,
                  double *out_mat9) {
  // Computes integrand f6(kE) such that:
  //   J_6 = int_0^inf (dkE/kE) f6(kE)
  //   f6(kE) = -(1/(32*pi)) int_0^1 dc sqrt(1-c^2) [FL^2 + 2 FT^2]
  // Note: maps c = (kE/2) * tan(psi) for psi in [0, atan(2/kE)].
  // When kE > 2, also smooth; for kE < 1, resolves Lorentzian peak at c ~ kE/2!
  double kE2 = kE * kE;
  double psimax = atan(2.0 / kE);
  double acc_FL2 = 0.0, acc_2FT2 = 0.0;
  double mat[9] = {0};
  for (int j = 0; j < nt; j++) {
    double psi = us[j] * psimax;
    double wp = wus[j] * psimax;
    double c = 0.5 * kE * tan(psi);
    if (c >= 1.0) continue;
    double c2 = c*c, s2 = 1.0 - c2, s = sqrt(s2);
    double dc = (kE2 + 4.0*c2) / (2.0*kE) * wp;
    double wt = s * dc;
    double s2v[2], l2v[2], x2v[2];
    if (use_feyn)
      eval_feynman_00_11(kE*c, kE*s, lam2_ph, nx, xs, wxs, nz, zs, wzs, s2v, l2v, x2v);
    else
      eval_yennie_00_11(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, s2v, l2v, x2v);
    double fl[3] = { s2v[0]/s2, l2v[0]/s2, x2v[0]/s2 };
    double ft[3] = { s2v[1],    l2v[1],    x2v[1]    };
    double flt = fl[0] + fl[1] + fl[2];
    double ftt = ft[0] + ft[1] + ft[2];
    acc_FL2  += wt * (flt * flt);
    acc_2FT2 += wt * (2.0 * ftt * ftt);
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++)
        mat[3*a + b] += wt * (fl[a]*fl[b] + 2.0*ft[a]*ft[b]);
  }
  double pref = -1.0 / (32.0 * M_PI);
  *out_FL2  = pref * acc_FL2;
  *out_2FT2 = pref * acc_2FT2;
  *out_tot  = pref * (acc_FL2 + acc_2FT2);
  for (int m = 0; m < 9; m++) out_mat9[m] = pref * mat[m];
}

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

void eval_vp_1loop_fast(int nk, const double *ks, const double *wlnk,
                        int nt, const double *us, const double *wus,
                        int nx, const double *xs, const double *wxs,
                        int nz, const double *zs, const double *wzs,
                        double *out_s, double *out_l, double *out_x) {
  double s_acc = 0.0, l_acc = 0.0, x_acc = 0.0;
  for (int i = 0; i < nk; i++) {
    double kE = ks[i], kE2 = kE*kE;
    double fk = wlnk[i] * (2.0 * kE2 * I1_exact(kE2));
    double psimax = atan(2.0 / kE);
    double as = 0.0, al = 0.0, ax = 0.0;
    for (int j = 0; j < nt; j++) {
      double psi = us[j]*psimax, wp = wus[j]*psimax, c = 0.5*kE*tan(psi);
      if (c >= 1.0) continue;
      double c2 = c*c, s2 = 1.0-c2, s = sqrt(s2);
      double dc = (kE2 + 4.0*c2)/(2.0*kE)*wp, wt = s*dc;
      double den = kE2 + 4.0*c2;
      double FL_H = -4.0/den, FT_H = 4.0*c2/den;
      double s2v[2], l2v[2], x2v[2];
      eval_yennie_00_11(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, s2v, l2v, x2v);
      as += wt * ((s2v[0]/s2)*FL_H + 2.0*s2v[1]*FT_H);
      al += wt * ((l2v[0]/s2)*FL_H + 2.0*l2v[1]*FT_H);
      ax += wt * ((x2v[0]/s2)*FL_H + 2.0*x2v[1]*FT_H);
    }
    s_acc += fk*as; l_acc += fk*al; x_acc += fk*ax;
  }
  double pref = -1.0 / (4.0 * M_PI);
  *out_s = pref*s_acc; *out_l = pref*l_acc; *out_x = pref*x_acc;
}
