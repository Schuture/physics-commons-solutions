#include <math.h>
#include <complex.h>
void eval_L_feynman(double k0E, double kz, double lam2, int nx, const double *xs, const double *wxs,
                    int nz, const double *zs, const double *wzs,
                    double *out_sig, double *out_lam, double *out_xi) {
  double kE2 = k0E*k0E + kz*kz;
  double complex k0 = I*k0E;
  double complex prop = -kE2 - 2.0*k0;
  double complex invP = 1.0 / prop;
  double complex invP2 = invP * invP;
  double complex s00=0, s11=0, s33=0, s03=0;
  double complex l00=0, l11=0, l33=0, l03=0, l30=0;
  double complex x00=0, x11=0, x33=0, x03=0, x30=0;
  // --- Sigma ---
  for (int i=0; i<nx; i++) {
    double x = xs[i], w = wxs[i];
    double D0 = x*x + (1.0-x)*lam2;
    double complex DS = D0 + x*(1.0-x)*(2.0*k0 + kE2);
    double complex lg = clog(D0 / DS);
    double complex cI = 4.0*lg + 4.0*x*(1.0-x*x)/D0;
    double complex cQ = -2.0*(1.0-x)*lg - 4.0*x*(1.0-x*x)/D0;
    s00 += w * invP2 * (cI*((-pow(k0E, 2) - pow(kz, 2) + 4)+I*(-4*k0E)) + cQ*((-5*pow(k0E, 2) - 3*pow(kz, 2) + 4)+I*(pow(k0E, 3) + k0E*pow(kz, 2) - 8*k0E)));
    s11 += w * invP2 * (cI*((pow(k0E, 2) + pow(kz, 2))+I*(0)) + cQ*((-pow(k0E, 2) + pow(kz, 2))+I*(pow(k0E, 3) + k0E*pow(kz, 2))));
    s33 += w * invP2 * (cI*((pow(k0E, 2) + pow(kz, 2))+I*(0)) + cQ*((-pow(k0E, 2) + pow(kz, 2))+I*(pow(k0E, 3) + k0E*pow(kz, 2))));
    s03 += w * invP2 * (cI*((2*kz)+I*(0)) + cQ*((-pow(k0E, 2)*kz - pow(kz, 3) + 2*kz)+I*(-2*k0E*kz)));
  }

  for (int i=0; i<nx; i++) {
    double x = xs[i], wx = wxs[i];
    double D0 = x*x + (1.0-x)*lam2;
    double dSig_x = 2.0*(1.0-x)*log(D0) + 2.0*(1.0-x) + 4.0*x*(1.0-x*x)/D0;
    for (int j=0; j<nz; j++) {
      double z = zs[j], w = wx * wzs[j];
      double complex DV = D0 + 2.0*x*(1.0-x)*z*k0 + x*z*(1.0-x*z)*kE2;
      double complex c_gam = -2.0*x*(clog(DV) + 2.0) + dSig_x;
      double complex m_x_DV = -x / DV;

      l00 += w * invP * (c_gam*((2)+I*(-k0E)) + m_x_DV*((4*pow(k0E, 2)*pow(x, 2)*pow(z, 2) + 4*pow(k0E, 2)*pow(x, 2)*z - 2*pow(k0E, 2)*x - 2*pow(k0E, 2) - 4*pow(kz, 2)*pow(x, 2)*pow(z, 2) + 4*pow(kz, 2)*pow(x, 2)*z - 2*pow(kz, 2)*x + 2*pow(kz, 2) - 4*pow(x, 2) - 8*x + 8)+I*(-2*pow(k0E, 3)*pow(x, 2)*pow(z, 2) + 2*pow(k0E, 3)*x*z - 2*k0E*pow(kz, 2)*pow(x, 2)*pow(z, 2) + 2*k0E*pow(kz, 2)*x*z + 8*k0E*pow(x, 2)*z + 2*k0E*pow(x, 2) + 8*k0E*x*z - 8*k0E)));
      l11 += w * invP * (c_gam*((0)+I*(-k0E)) + m_x_DV*((-4*pow(k0E, 2)*pow(x, 2)*z + 4*pow(k0E, 2)*x*z + 2*pow(k0E, 2)*x - 2*pow(k0E, 2) - 2*pow(kz, 2)*x + 2*pow(kz, 2))+I*(2*pow(k0E, 3)*pow(x, 2)*pow(z, 2) - 2*pow(k0E, 3)*x*z + 2*k0E*pow(kz, 2)*pow(x, 2)*pow(z, 2) - 2*k0E*pow(kz, 2)*x*z - 2*k0E*pow(x, 2) + 4*k0E*x)));
      l33 += w * invP * (c_gam*((0)+I*(-k0E)) + m_x_DV*((-4*pow(k0E, 2)*pow(x, 2)*z + 4*pow(k0E, 2)*x*z + 2*pow(k0E, 2)*x - 2*pow(k0E, 2) - 4*pow(kz, 2)*pow(x, 2)*z - 4*pow(kz, 2)*x*z + 2*pow(kz, 2)*x + 2*pow(kz, 2))+I*(2*pow(k0E, 3)*pow(x, 2)*pow(z, 2) - 2*pow(k0E, 3)*x*z + 2*k0E*pow(kz, 2)*pow(x, 2)*pow(z, 2) - 2*k0E*pow(kz, 2)*x*z - 2*k0E*pow(x, 2) + 4*k0E*x)));
      l03 += w * invP * (c_gam*((kz)+I*(0)) + m_x_DV*((-2*pow(k0E, 2)*kz*pow(x, 2)*pow(z, 2) + 2*pow(k0E, 2)*kz*x*z - 2*pow(kz, 3)*pow(x, 2)*pow(z, 2) + 2*pow(kz, 3)*x*z - 2*kz*pow(x, 2) - 4*kz*x + 4*kz)+I*(8*k0E*kz*x*z - 4*k0E*kz)));
      l30 += w * invP * (c_gam*((kz)+I*(0)) + m_x_DV*((2*pow(k0E, 2)*kz*pow(x, 2)*pow(z, 2) - 2*pow(k0E, 2)*kz*x*z + 2*pow(kz, 3)*pow(x, 2)*pow(z, 2) - 2*pow(kz, 3)*x*z - 8*kz*pow(x, 2)*z + 2*kz*pow(x, 2) - 8*kz*x*z + 4*kz)+I*(8*k0E*kz*pow(x, 2)*pow(z, 2) - 4*k0E*kz)));
    }
  }

  for (int i=0; i<nx; i++) {
    double x = xs[i], wx = wxs[i];
    double D0 = x*x + (1.0-x)*lam2;
    for (int j=0; j<nz; j++) {
      double z = zs[j], w = wx * wzs[j];
      double complex DV = D0 + 2.0*x*(1.0-x)*z*k0 + x*z*(1.0-x*z)*kE2;
      double wt = x*x*(1.0-z);
      double complex fC = wt / (DV * DV);
      double complex fQ = -wt / (2.0 * DV);

      x00 += w * (fC*((-6*pow(k0E, 2)*pow(x, 3)*pow(z, 2) - 6*pow(k0E, 2)*pow(x, 2)*pow(z, 2) + 4*pow(k0E, 2)*pow(x, 2)*z + 4*pow(k0E, 2)*x*z + 6*pow(kz, 2)*pow(x, 3)*pow(z, 2) - 2*pow(kz, 2)*pow(x, 2)*pow(z, 2) - 4*pow(kz, 2)*pow(x, 2)*z - 4*pow(kz, 2)*x*z + 2*pow(x, 3) + 6*pow(x, 2) - 12*x + 8)+I*(2*pow(k0E, 3)*pow(x, 3)*pow(z, 3) - 2*pow(k0E, 3)*pow(x, 2)*pow(z, 2) - 6*k0E*pow(kz, 2)*pow(x, 3)*pow(z, 3) + 6*k0E*pow(kz, 2)*pow(x, 2)*pow(z, 2) - 6*k0E*pow(x, 3)*z - 12*k0E*pow(x, 2)*z + 2*k0E*pow(x, 2) + 12*k0E*x*z + 4*k0E*x - 4*k0E)) + fQ*((12 - 12*x)+I*(12*k0E*x*z - 4*k0E)));
      x11 += w * (fC*((-6*pow(k0E, 2)*pow(x, 3)*pow(z, 2) + 2*pow(k0E, 2)*pow(x, 2)*pow(z, 2) + 4*pow(k0E, 2)*pow(x, 2)*z + 4*pow(k0E, 2)*x*z - 2*pow(kz, 2)*pow(x, 3)*pow(z, 2) - 2*pow(kz, 2)*pow(x, 2)*pow(z, 2) + 4*pow(kz, 2)*pow(x, 2)*z + 4*pow(kz, 2)*x*z + 2*pow(x, 3) - 2*pow(x, 2) - 4*x)+I*(2*pow(k0E, 3)*pow(x, 3)*pow(z, 3) - 2*pow(k0E, 3)*pow(x, 2)*pow(z, 2) + 2*k0E*pow(kz, 2)*pow(x, 3)*pow(z, 3) - 2*k0E*pow(kz, 2)*pow(x, 2)*pow(z, 2) - 6*k0E*pow(x, 3)*z + 4*k0E*pow(x, 2)*z + 2*k0E*pow(x, 2) + 4*k0E*x*z + 4*k0E*x - 4*k0E)) + fQ*((4*x - 4)+I*(-4*k0E*x*z - 4*k0E)));
      x33 += w * (fC*((-6*pow(k0E, 2)*pow(x, 3)*pow(z, 2) + 2*pow(k0E, 2)*pow(x, 2)*pow(z, 2) + 4*pow(k0E, 2)*pow(x, 2)*z + 4*pow(k0E, 2)*x*z + 6*pow(kz, 2)*pow(x, 3)*pow(z, 2) + 6*pow(kz, 2)*pow(x, 2)*pow(z, 2) - 4*pow(kz, 2)*pow(x, 2)*z - 4*pow(kz, 2)*x*z + 2*pow(x, 3) - 2*pow(x, 2) - 4*x)+I*(2*pow(k0E, 3)*pow(x, 3)*pow(z, 3) - 2*pow(k0E, 3)*pow(x, 2)*pow(z, 2) - 6*k0E*pow(kz, 2)*pow(x, 3)*pow(z, 3) + 6*k0E*pow(kz, 2)*pow(x, 2)*pow(z, 2) - 6*k0E*pow(x, 3)*z + 4*k0E*pow(x, 2)*z + 2*k0E*pow(x, 2) + 4*k0E*x*z + 4*k0E*x - 4*k0E)) + fQ*((4*x - 4)+I*(-4*k0E*x*z - 4*k0E)));
      x03 += w * (fC*((-6*pow(k0E, 2)*kz*pow(x, 3)*pow(z, 3) + 6*pow(k0E, 2)*kz*pow(x, 2)*pow(z, 2) + 2*pow(kz, 3)*pow(x, 3)*pow(z, 3) - 2*pow(kz, 3)*pow(x, 2)*pow(z, 2) + 6*kz*pow(x, 3)*z + 4*kz*pow(x, 2)*z - 2*kz*pow(x, 2) - 8*kz*x*z - 4*kz*x + 4*kz)+I*(-12*k0E*kz*pow(x, 3)*pow(z, 2) - 4*k0E*kz*pow(x, 2)*pow(z, 2) + 8*k0E*kz*pow(x, 2)*z + 8*k0E*kz*x*z)) + fQ*((-4*kz*x*z + 4*kz)+I*(0)));
      x30 += w * (fC*((-6*pow(k0E, 2)*kz*pow(x, 3)*pow(z, 3) + 6*pow(k0E, 2)*kz*pow(x, 2)*pow(z, 2) + 2*pow(kz, 3)*pow(x, 3)*pow(z, 3) - 2*pow(kz, 3)*pow(x, 2)*pow(z, 2) + 6*kz*pow(x, 3)*z + 4*kz*pow(x, 2)*z - 2*kz*pow(x, 2) - 8*kz*x*z - 4*kz*x + 4*kz)+I*(-12*k0E*kz*pow(x, 3)*pow(z, 2) - 4*k0E*kz*pow(x, 2)*pow(z, 2) + 8*k0E*kz*pow(x, 2)*z + 8*k0E*kz*x*z)) + fQ*((-4*kz*x*z + 4*kz)+I*(0)));
    }
  }

  out_sig[0] = 2.0 * creal(s00);
  out_sig[1] = 2.0 * creal(s11);
  out_sig[2] = 2.0 * creal(s33);
  out_sig[3] = 2.0 * cimag(s03);

  out_lam[0] = 4.0 * creal(l00);
  out_lam[1] = 4.0 * creal(l11);
  out_lam[2] = 4.0 * creal(l33);
  out_lam[3] = 2.0 * cimag(l03 + l30);

  out_xi[0] = 2.0 * creal(x00);
  out_xi[1] = 2.0 * creal(x11);
  out_xi[2] = 2.0 * creal(x33);
  out_xi[3] = cimag(x03 + x30);
}
