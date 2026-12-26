#include <math.h>
#include <complex.h>
typedef struct { double l00, l11, l33, l03_im; } Lcomp;
static inline double complex c_eval_sig(int mu, int nu, double k0E, double kz, double x) {
  double kE2 = k0E*k0E + kz*kz;
  double complex d1 = x + kE2*(1.0-x) + 2.0*I*k0E*(1.0-x);
  double complex f = -3.0*x / d1;
  if (mu==0 && nu==0) return f * ((1) + I*(-k0E));
  if (mu==1 && nu==1) return f * ((1) + I*(-k0E));
  if (mu==3 && nu==3) return f * ((1) + I*(-k0E));
  if (mu==0 && nu==3) return f * ((kz) + I*(0));
  if (mu==3 && nu==0) return f * ((kz) + I*(0));
  return 0.0;
}

static void eval_integrand_lam(double k0E, double kz, double x, double z,
    double complex *o00, double complex *o11, double complex *o33, double complex *o03, double complex *o30) {
  double kE2 = k0E*k0E + kz*kz;
  double Dr = x + kE2*z*(1.0 - x*z);
  double Di = 2.0*k0E*(1.0 - x)*z;
  double complex D = Dr + I*Di;
  double complex invD = 1.0 / D;
  double complex invD2 = invD * invD;
  double complex invP = 1.0 / (-kE2 - 2.0*I*k0E);

  *o00 = invP * ( ((-3*Di*k0E*x + 6*Di*k0E - 6*Dr*x + 12*Dr - 6*(k0E*k0E)*(x*x)*(z*z) - 6*(k0E*k0E)*(x*x)*z + 6*(k0E*k0E)*x*z + 12*(k0E*k0E)*x - 12*(k0E*k0E) + 2*(kz*kz)*(x*x)*(z*z) - 4*(kz*kz)*(x*x)*z + 4*(kz*kz)*x*z - 2*(kz*kz)*x - 6*(kz*kz) + 6*(x*x) - 12*x)+I*(-6*Di*x + 12*Di + 3*Dr*k0E*x - 6*Dr*k0E + 3*(k0E*k0E*k0E)*(x*x)*(z*z) - 6*(k0E*k0E*k0E)*x*z + 3*(k0E*k0E*k0E) + 3*k0E*(kz*kz)*(x*x)*(z*z) - 6*k0E*(kz*kz)*x*z + 3*k0E*(kz*kz) - 12*k0E*(x*x)*z - 3*k0E*(x*x) - 12*k0E*x*z + 30*k0E*x - 12*k0E))*invD + ((-4*(k0E*k0E)*(kz*kz)*(x*x)*(z*z) + 4*(k0E*k0E)*(kz*kz)*x*(z*z) - 4*(kz*kz*kz*kz)*(x*x)*(z*z) + 4*(kz*kz*kz*kz)*x*(z*z) - 16*(kz*kz)*(x*x)*(z*z) + 16*(kz*kz)*(x*x)*z + 16*(kz*kz)*x*(z*z) - 16*(kz*kz)*x*z)+I*(-8*k0E*(kz*kz)*(x*x)*z + 8*k0E*(kz*kz)*x*z))*invD2 );
  *o11 = invP * ( ((-3*Di*k0E*x + 6*Di*k0E + 2*(k0E*k0E)*(x*x)*z - 2*(k0E*k0E)*x*z + 8*(k0E*k0E)*x - 6*(k0E*k0E) - 2*(kz*kz)*x)+I*(3*Dr*k0E*x - 6*Dr*k0E - (k0E*k0E*k0E)*(x*x)*(z*z) - 2*(k0E*k0E*k0E)*x*z + 3*(k0E*k0E*k0E) - k0E*(kz*kz)*(x*x)*(z*z) - 2*k0E*(kz*kz)*x*z + 3*k0E*(kz*kz) + k0E*(x*x) - 2*k0E*x))*invD + ((-4*(k0E*k0E)*(kz*kz)*(x*x)*(z*z) + 4*(k0E*k0E)*(kz*kz)*x*(z*z) - 4*(kz*kz*kz*kz)*(x*x)*(z*z) + 4*(kz*kz*kz*kz)*x*(z*z))+I*(-8*k0E*(kz*kz)*(x*x)*z + 8*k0E*(kz*kz)*x*z))*invD2 );
  *o33 = invP * ( ((-3*Di*k0E*x + 6*Di*k0E + 2*(k0E*k0E)*(x*x)*z - 2*(k0E*k0E)*x*z + 8*(k0E*k0E)*x - 6*(k0E*k0E) + 4*(kz*kz)*(x*x)*z + 4*(kz*kz)*x*z - 6*(kz*kz)*x)+I*(3*Dr*k0E*x - 6*Dr*k0E - (k0E*k0E*k0E)*(x*x)*(z*z) - 2*(k0E*k0E*k0E)*x*z + 3*(k0E*k0E*k0E) - k0E*(kz*kz)*(x*x)*(z*z) - 2*k0E*(kz*kz)*x*z + 3*k0E*(kz*kz) + k0E*(x*x) - 2*k0E*x))*invD + ((-4*(k0E*k0E)*(kz*kz)*(x*x)*(z*z) + 4*(k0E*k0E)*(kz*kz)*x*(z*z) - 4*(kz*kz*kz*kz)*(x*x)*(z*z) + 4*(kz*kz*kz*kz)*x*(z*z))+I*(-8*k0E*(kz*kz)*(x*x)*z + 8*k0E*(kz*kz)*x*z))*invD2 );
  *o03 = invP * ( ((-3*Dr*kz*x + 6*Dr*kz + (k0E*k0E)*kz*(x*x)*(z*z) + 2*(k0E*k0E)*kz*x*z - 3*(k0E*k0E)*kz + (kz*kz*kz)*(x*x)*(z*z) + 2*(kz*kz*kz)*x*z - 3*(kz*kz*kz) + 3*kz*(x*x) - 6*kz*x)+I*(-3*Di*kz*x + 6*Di*kz - 2*k0E*kz*(x*x)*z - 6*k0E*kz*x*z + 14*k0E*kz*x - 6*k0E*kz))*invD + ((-8*(k0E*k0E)*kz*(x*x)*(z*z) - 4*(k0E*k0E)*kz*(x*x)*z + 8*(k0E*k0E)*kz*x*(z*z) + 4*(k0E*k0E)*kz*x*z - 8*(kz*kz*kz)*(x*x)*(z*z) + 4*(kz*kz*kz)*(x*x)*z + 8*(kz*kz*kz)*x*(z*z) - 4*(kz*kz*kz)*x*z)+I*(4*(k0E*k0E*k0E)*kz*(x*x)*(z*z) - 4*(k0E*k0E*k0E)*kz*x*(z*z) + 4*k0E*(kz*kz*kz)*(x*x)*(z*z) - 4*k0E*(kz*kz*kz)*x*(z*z) - 8*k0E*kz*(x*x)*z + 8*k0E*kz*x*z))*invD2 );
  *o30 = invP * ( ((-3*Dr*kz*x + 6*Dr*kz - 3*(k0E*k0E)*kz*(x*x)*(z*z) + 6*(k0E*k0E)*kz*x*z - 3*(k0E*k0E)*kz - 3*(kz*kz*kz)*(x*x)*(z*z) + 6*(kz*kz*kz)*x*z - 3*(kz*kz*kz) + 8*kz*(x*x)*z - kz*(x*x) + 8*kz*x*z - 10*kz*x)+I*(-3*Di*kz*x + 6*Di*kz - 8*k0E*kz*(x*x)*(z*z) - 2*k0E*kz*(x*x)*z + 2*k0E*kz*x*z + 14*k0E*kz*x - 6*k0E*kz))*invD + ((-8*(k0E*k0E)*kz*(x*x)*(z*z) - 4*(k0E*k0E)*kz*(x*x)*z + 8*(k0E*k0E)*kz*x*(z*z) + 4*(k0E*k0E)*kz*x*z - 8*(kz*kz*kz)*(x*x)*(z*z) + 4*(kz*kz*kz)*(x*x)*z + 8*(kz*kz*kz)*x*(z*z) - 4*(kz*kz*kz)*x*z)+I*(4*(k0E*k0E*k0E)*kz*(x*x)*(z*z) - 4*(k0E*k0E*k0E)*kz*x*(z*z) + 4*k0E*(kz*kz*kz)*(x*x)*(z*z) - 4*k0E*(kz*kz*kz)*x*(z*z) - 8*k0E*kz*(x*x)*z + 8*k0E*kz*x*z))*invD2 );
}

static void eval_integrand_xi(double k0E, double kz, double x, double z,
    double complex *o00, double complex *o11, double complex *o33, double complex *o03, double complex *o30) {
  double kE2 = k0E*k0E + kz*kz;
  double Dr = x + kE2*z*(1.0 - x*z);
  double Di = 2.0*k0E*(1.0 - x)*z;
  double complex D = Dr + I*Di;
  double complex invD = 1.0 / D;
  double complex invD2 = invD * invD;
  double complex invD3 = invD2 * invD;
  double wt = x * (1.0 - z);

  *o00 = wt * ( ((12*x - 18)+I*(-12*k0E*x*z + 6*k0E))*invD + ((-18*(k0E*k0E)*x*(z*z) + 12*(k0E*k0E)*z + 8*(kz*kz)*(x*x)*(z*z) - 6*(kz*kz)*x*(z*z) - 4*(kz*kz)*x*z - 4*(kz*kz)*z + 6*x)+I*(-8*k0E*(kz*kz)*(x*x)*(z*z*z) + 8*k0E*(kz*kz)*x*(z*z) - 24*k0E*x*z + 24*k0E*z))*invD2 + ((-16*(kz*kz)*(x*x)*(z*z) + 48*(kz*kz)*x*(z*z) - 32*(kz*kz)*(z*z))+I*(16*k0E*(kz*kz)*(x*x)*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z) + 16*k0E*(kz*kz)*(z*z)))*invD3 );
  *o11 = wt * ( ((4*x - 2)+I*(-4*k0E*x*z + 6*k0E))*invD + ((-6*(k0E*k0E)*x*(z*z) + 12*(k0E*k0E)*z - 2*(kz*kz)*x*(z*z) + 4*(kz*kz)*x*z + 4*(kz*kz)*z - 6*x)+I*(0))*invD2 + ((-16*(kz*kz)*(x*x)*(z*z) + 16*(kz*kz)*x*(z*z))+I*(16*k0E*(kz*kz)*(x*x)*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z) + 16*k0E*(kz*kz)*(z*z)))*invD3 );
  *o33 = wt * ( ((4*x - 2)+I*(-4*k0E*x*z + 6*k0E))*invD + ((-6*(k0E*k0E)*x*(z*z) + 12*(k0E*k0E)*z + 8*(kz*kz)*(x*x)*(z*z) + 6*(kz*kz)*x*(z*z) - 4*(kz*kz)*x*z - 4*(kz*kz)*z - 6*x)+I*(-8*k0E*(kz*kz)*(x*x)*(z*z*z) + 8*k0E*(kz*kz)*x*(z*z)))*invD2 + ((-16*(kz*kz)*(x*x)*(z*z) + 16*(kz*kz)*x*(z*z))+I*(16*k0E*(kz*kz)*(x*x)*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z*z) - 16*k0E*(kz*kz)*x*(z*z) + 16*k0E*(kz*kz)*(z*z)))*invD3 );
  *o03 = wt * ( ((8*kz*x*z - 6*kz)+I*(0))*invD + ((-4*(k0E*k0E)*kz*(x*x)*(z*z*z) + 4*(k0E*k0E)*kz*x*(z*z) + 4*(kz*kz*kz)*(x*x)*(z*z*z) - 4*(kz*kz*kz)*x*(z*z) + 4*kz*(x*x)*z - 8*kz*x*z + 4*kz*z)+I*(-8*k0E*kz*(x*x)*(z*z) - 12*k0E*kz*x*(z*z) + 4*k0E*kz*x*z + 16*k0E*kz*z))*invD2 + ((-16*(kz*kz*kz)*(x*x)*(z*z*z) + 16*(kz*kz*kz)*x*(z*z*z) + 16*(kz*kz*kz)*x*(z*z) - 16*(kz*kz*kz)*(z*z))+I*(0))*invD3 );
  *o30 = wt * ( ((8*kz*x*z - 6*kz)+I*(0))*invD + ((-4*(k0E*k0E)*kz*(x*x)*(z*z*z) + 4*(k0E*k0E)*kz*x*(z*z) + 4*(kz*kz*kz)*(x*x)*(z*z*z) - 4*(kz*kz*kz)*x*(z*z) + 4*kz*(x*x)*z - 8*kz*x*z + 4*kz*z)+I*(-8*k0E*kz*(x*x)*(z*z) - 12*k0E*kz*x*(z*z) + 4*k0E*kz*x*z + 16*k0E*kz*z))*invD2 + ((-16*(kz*kz*kz)*(x*x)*(z*z*z) + 16*(kz*kz*kz)*x*(z*z*z) + 16*(kz*kz*kz)*x*(z*z) - 16*(kz*kz*kz)*(z*z))+I*(0))*invD3 );
}

void eval_L_yennie(double k0E, double kz, int nx, const double *xs, const double *wxs,
                   int nz, const double *zs, const double *wzs,
                   double *out_sig, double *out_lam, double *out_xi) {
  // out_*: [l00, l11, l33, l03_im] for full symmetric tensor (dir(k)+dir(-k)^T),
  // normalized WITHOUT alpha/(4*pi) (same normalization as 0012372 Eqs. 8, 15, 31).
  double complex s00=0, s11=0, s33=0, s03=0;
  for (int i=0; i<nx; i++) {
    double x = xs[i], w = wxs[i];
    s00 += w * c_eval_sig(0,0,k0E,kz,x);
    s11 += w * c_eval_sig(1,1,k0E,kz,x);
    s33 += w * c_eval_sig(3,3,k0E,kz,x);
    s03 += w * c_eval_sig(0,3,k0E,kz,x);
  }
  out_sig[0] = 2.0 * creal(s00);
  out_sig[1] = 2.0 * creal(s11);
  out_sig[2] = 2.0 * creal(s33);
  out_sig[3] = 2.0 * cimag(s03);

  double complex l00=0, l11=0, l33=0, l03=0, l30=0;
  double complex x00=0, x11=0, x33=0, x03=0, x30=0;
  for (int i=0; i<nx; i++) {
    double x = xs[i], wx = wxs[i];
    for (int j=0; j<nz; j++) {
      double z = zs[j], w = wx * wzs[j];
      double complex a00,a11,a33,a03,a30;
      eval_integrand_lam(k0E, kz, x, z, &a00,&a11,&a33,&a03,&a30);
      l00 += w*a00; l11 += w*a11; l33 += w*a33; l03 += w*a03; l30 += w*a30;
      eval_integrand_xi(k0E, kz, x, z, &a00,&a11,&a33,&a03,&a30);
      x00 += w*a00; x11 += w*a11; x33 += w*a33; x03 += w*a03; x30 += w*a30;
    }
  }
  // 2*L_lam_sym = L_lam + L_lam^T, then + (k->-k)^T => 2*Re diag, 2*Im(l03+l30)
  out_lam[0] = 4.0 * creal(l00);
  out_lam[1] = 4.0 * creal(l11);
  out_lam[2] = 4.0 * creal(l33);
  out_lam[3] = 2.0 * cimag(l03 + l30);

  out_xi[0] = 2.0 * creal(x00);
  out_xi[1] = 2.0 * creal(x11);
  out_xi[2] = 2.0 * creal(x33);
  out_xi[3] = cimag(x03 + x30);
}
