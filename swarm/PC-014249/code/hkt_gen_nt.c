/*
 * hkt_gen.c -- EXACT Incompressible 3D Line-Tied HKT RMHD Equilibrium Solver
 * using the Symplectic Generating Function g(x0, y, z0)!
 *
 * Canonical transformation (x0, y0) -> (x, y) with EXACT J = det D(x,y)/D(x0,y0) === 1:
 *   x(x0, y, z)  = x0 + g_y(x0, y, z)
 *   y0(x0, y, z) = y  + g_x0(x0, y, z)
 * Invertibility condition: h = 1 + g_{x0 y} > 0 everywhere.
 *
 * Magnetic field (exact div B === 0, B_z === 1):
 *   B_y = (x0 - g_{x0 z}) / h
 *   B_x = g_{y z} + g_{yy} * B_y
 *
 * Newcomb's exact RMHD potential energy (d^3 x0 = h dx0 dy dz):
 *   V[g] = 0.5 * int (B_x^2 + B_y^2) * h dx0 dy dz
 *
 * Exact FIXED linear Dirichlet boundary condition on conducting wall x0 = a:
 *   g(a, y, z) = -(delta / k) * sin(k * y) * sin(pi * z / L)   [zero aliasing!]
 * Exact line-tied footpoint BC: g(x0, y, 0) = 0.
 * Exact symmetries on quarter domain (x0 in [0, a], y in [-0.5, 0.5), z in [0, L/2]):
 *   S1: g(-x0, -y, z) = +g(x0, y, z)
 *   S2: g(x0, -y, L-z) = -g(x0, y, z)  =>  g(x0, -y, L/2) = -g(x0, y, L/2), g(0, y, L/2) = 0.
 *
 * Discretization: Mapped Spectral (Cheb-Lobatto x Fourier-odd x Cheb-Lobatto)
 * with exact separable 2x Gauss-Legendre / uniform dealiasing.
 *
 * Compile: gcc -O3 -march=native -fopenmp hkt_gen.c -lm -o hkt_gen
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    double a, k, delta, L;
    double sx, ay, sz, over;
    int nx, ny, nz;
    int max_iter, m_lbfgs, n_threads;
    double gtol;
    int newton, cg_max, pre_lbfgs;
    double cgtol;
} Params;

typedef struct {
    int nx, ny, nz, nxp, nyp, nzp, mx, my, mz, nn, nq, n_dofs;
    double a, k, delta, L, sx, ay, sz;
    double *xv, *yv, *zv, *w_sin;
    double *Dx, *Dy, *Dz, *Dxx, *Dyy;
    double *xq, *yq, *zq, *wxq, *wyq, *wzq;
    /* 1D matrices [m_q x n_p] for g_x0z, g_x0y, g_yz, g_yy */
    double *Bx, *BDx, *BxT, *BDxT;
    double *By, *BDy, *BD2y, *ByT, *BDyT, *BD2yT;
    double *Bz, *BDz, *BzT, *BDzT;
    /* DOF & symmetry */
    int *dof_map, *dof_node;
    int *sym_src, *sym_dst, *sym_sgn;
    int n_sym;
    double *g_wall; /* fixed Dirichlet value on x0=a */
    double *dx_eff, *dy_eff, *dz_eff, *wnx, *wny, *wnz;
    double *vol_q;
    double vol_exact;
} Gen;

static inline int idN(const Gen *s, int i, int j, int m) { return (i*s->nyp + j)*s->nzp + m; }

static void gauss_legendre_01(int n, double *x, double *w) {
    int m = (n + 1) / 2;
    for (int i = 0; i < m; i++) {
        double z = cos(M_PI * (i + 0.75) / (n + 0.5)), pp = 0.0;
        for (int it = 0; it < 60; it++) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; j++) { double p3=p2; p2=p1; p1=((2*j-1)*z*p2-(j-1)*p3)/j; }
            pp = n*(z*p1-p2)/(z*z-1.0);
            double dz = p1/pp; z -= dz; if (fabs(dz)<1e-15) break;
        }
        x[i]=0.5*(1-z); x[n-1-i]=0.5*(1+z);
        double wi=1.0/((1-z*z)*pp*pp); w[i]=wi; w[n-1-i]=wi;
    }
}

static void cheb_lobatto_01(int N, double *s, double *bw, double *D, double *cw) {
    for (int i=0;i<=N;i++) {
        s[i]=0.5*(1.0-cos(M_PI*i/N));
        bw[i]=((i&1)?-1.0:1.0)*((i==0||i==N)?0.5:1.0);
        double th=M_PI*i/N, sm=0.0;
        for (int k=1;k<=N/2;k++) sm+=((2*k==N)?1.0:2.0)*cos(2*k*th)/(4.0*k*k-1.0);
        cw[i]=0.5*(((i==0||i==N)?1.0:2.0)/N)*(1.0-sm);
    }
    for (int i=0;i<=N;i++) {
        double ci=(i==0||i==N)?2.0:1.0, rs=0.0;
        for (int j=0;j<=N;j++) {
            if (i==j) { D[i*(N+1)+j]=0; continue; }
            double cj=(j==0||j==N)?2.0:1.0;
            double v=(ci/cj)*(((i+j)&1)?-1.0:1.0)/(s[i]-s[j]);
            D[i*(N+1)+j]=v; rs+=v;
        }
        D[i*(N+1)+i]=-rs;
    }
}

static void build_cheb_interp(int N, const double *s, const double *bw, int mq, const double *t, double *B) {
    for (int q=0;q<mq;q++) {
        int ex=-1; for (int j=0;j<=N;j++) if (fabs(t[q]-s[j])<1e-14){ex=j;break;}
        if (ex>=0) { for (int j=0;j<=N;j++) B[q*(N+1)+j]=(j==ex)?1.0:0.0; continue; }
        double den=0.0;
        for (int j=0;j<=N;j++) { double v=bw[j]/(t[q]-s[j]); B[q*(N+1)+j]=v; den+=v; }
        for (int j=0;j<=N;j++) B[q*(N+1)+j]/=den;
    }
}

static void fourier_odd_01(int N, double *u, double *D, double *D2) {
    int K=(N-1)/2;
    for (int j=0;j<N;j++) u[j]=(double)j/N;
    for (int i=0;i<N;i++) {
        double rs=0, rs2=0;
        for (int j=0;j<N;j++) {
            double d = u[i] - u[j];
            double dv=0, d2v=0;
            for (int k=1;k<=K;k++) {
                double ang=2*M_PI*k*d;
                dv  += -4*M_PI*k*sin(ang);
                d2v += -8*M_PI*M_PI*k*k*cos(ang);
            }
            D[i*N+j]=dv/N; D2[i*N+j]=d2v/N;
            rs+=D[i*N+j]; rs2+=D2[i*N+j];
        }
        (void)rs; (void)rs2;
    }
}

static void build_fourier_all(int N, const double *u, int mq, const double *v,
                              double *B, double *BD, double *BD2) {
    int K=(N-1)/2;
    for (int q=0;q<mq;q++) for (int j=0;j<N;j++) {
        double d=v[q]-u[j], val=1.0, dv=0.0, d2v=0.0;
        for (int k=1;k<=K;k++) {
            double ang=2*M_PI*k*d, c=cos(ang), sn=sin(ang), wk=2*M_PI*k;
            val += 2*c;
            dv  += -2*wk*sn;
            d2v += -2*wk*wk*c;
        }
        B[q*N+j]=val/N; BD[q*N+j]=dv/N; BD2[q*N+j]=d2v/N;
    }
}

static void mat_mul(int m, int k, int n, const double *A, const double *B, double *C) {
    for (int i=0;i<m;i++) for (int j=0;j<n;j++) {
        double s=0; for (int p=0;p<k;p++) s+=A[i*k+p]*B[p*n+j]; C[i*n+j]=s;
    }
}
static void transpose(int m, int n, const double *A, double *AT) {
    for (int i=0;i<m;i++) for (int j=0;j<n;j++) AT[j*m+i]=A[i*n+j];
}

static Gen *create_gen(const Params *P) {
    Gen *s = (Gen*)calloc(1, sizeof(Gen));
    if (P->ny % 2 != 1) { fprintf(stderr, "ERROR: ny must be odd!\n"); exit(1); }
    int mx=(int)ceil(P->over*P->nx);
    int my=(int)ceil(P->over*P->ny); if (my%2==0) my++;
    int mz=(int)ceil(P->over*P->nz);
    s->nx=P->nx; s->ny=P->ny; s->nz=P->nz;
    s->nxp=P->nx+1; s->nyp=P->ny; s->nzp=P->nz+1;
    s->mx=mx; s->my=my; s->mz=mz;
    s->nn=s->nxp*s->nyp*s->nzp; s->nq=mx*my*mz;
    s->a=P->a; s->k=P->k; s->delta=P->delta; s->L=P->L;
    s->sx=P->sx; s->ay=P->ay; s->sz=P->sz;
    s->vol_exact = P->a * 1.0 * 0.5 * P->L;

    /* X */
    double *sn=(double*)malloc(s->nxp*sizeof(double)), *bwx=(double*)malloc(s->nxp*sizeof(double));
    double *Dxu=(double*)malloc(s->nxp*s->nxp*sizeof(double)), *cwx=(double*)malloc(s->nxp*sizeof(double));
    cheb_lobatto_01(s->nx, sn, bwx, Dxu, cwx);
    double *sqx=(double*)malloc(mx*sizeof(double)), *wqx=(double*)malloc(mx*sizeof(double));
    gauss_legendre_01(mx, sqx, wqx);
    s->xv=(double*)malloc(s->nxp*sizeof(double)); s->wnx=(double*)malloc(s->nxp*sizeof(double));
    s->dx_eff=(double*)malloc(s->nxp*sizeof(double)); s->Dx=(double*)malloc(s->nxp*s->nxp*sizeof(double));
    s->Dxx=(double*)malloc(s->nxp*s->nxp*sizeof(double));
    for (int i=0;i<s->nxp;i++) {
        double t=sn[i];
        double xp=(P->sx>1e-10)?P->a*P->sx*cosh(P->sx*t)/sinh(P->sx):P->a;
        s->xv[i]=(P->sx>1e-10)?P->a*sinh(P->sx*t)/sinh(P->sx):P->a*t;
        s->wnx[i]=cwx[i]*xp;
        for (int j=0;j<s->nxp;j++) s->Dx[i*s->nxp+j]=Dxu[i*s->nxp+j]/xp;
    }
    mat_mul(s->nxp, s->nxp, s->nxp, s->Dx, s->Dx, s->Dxx);
    for (int i=0;i<s->nxp;i++) {
        double dl=(i>0)?(s->xv[i]-s->xv[i-1]):(s->xv[1]-s->xv[0]);
        double dr=(i<s->nx)?(s->xv[i+1]-s->xv[i]):(s->xv[i]-s->xv[i-1]);
        s->dx_eff[i]=0.5*(dl+dr);
    }
    s->Bx=(double*)malloc(mx*s->nxp*sizeof(double)); s->BDx=(double*)malloc(mx*s->nxp*sizeof(double));
    s->BxT=(double*)malloc(s->nxp*mx*sizeof(double)); s->BDxT=(double*)malloc(s->nxp*mx*sizeof(double));
    build_cheb_interp(s->nx, sn, bwx, mx, sqx, s->Bx);
    mat_mul(mx, s->nxp, s->nxp, s->Bx, Dxu, s->BDx);
    s->xq=(double*)malloc(mx*sizeof(double)); s->wxq=(double*)malloc(mx*sizeof(double));
    for (int q=0;q<mx;q++) {
        double t=sqx[q];
        double xp=(P->sx>1e-10)?P->a*P->sx*cosh(P->sx*t)/sinh(P->sx):P->a;
        s->xq[q]=(P->sx>1e-10)?P->a*sinh(P->sx*t)/sinh(P->sx):P->a*t;
        s->wxq[q]=wqx[q]*xp;
        for (int j=0;j<s->nxp;j++) s->BDx[q*s->nxp+j]/=xp;
    }
    transpose(mx,s->nxp,s->Bx,s->BxT); transpose(mx,s->nxp,s->BDx,s->BDxT);
    free(sn); free(bwx); free(Dxu); free(cwx); free(sqx); free(wqx);

    /* Y (periodic odd, mapped: y(u) = u - (ay/(2pi)) sin(2pi u), exact chain rule for d^2/dy^2!)
     * dy/du = yp, d^2y/du^2 = ypp = 2*pi*ay*sin(2*pi*u)
     * d/dy = (1/yp) d/du
     * d^2/dy^2 = (1/yp^2) d^2/du^2 - (ypp/yp^3) d/du
     */
    double *un=(double*)malloc(s->nyp*sizeof(double)), *Dyu=(double*)malloc(s->nyp*s->nyp*sizeof(double)), *D2yu=(double*)malloc(s->nyp*s->nyp*sizeof(double));
    fourier_odd_01(s->ny, un, Dyu, D2yu);
    s->yv=(double*)malloc(s->nyp*sizeof(double)); s->wny=(double*)malloc(s->nyp*sizeof(double));
    s->dy_eff=(double*)malloc(s->nyp*sizeof(double));
    s->Dy=(double*)malloc(s->nyp*s->nyp*sizeof(double)); s->Dyy=(double*)malloc(s->nyp*s->nyp*sizeof(double));
    for (int j=0;j<s->nyp;j++) {
        double u=(un[j]>0.5)?(un[j]-1.0):un[j];
        double yp=1.0-P->ay*cos(2*M_PI*u), ypp=2*M_PI*P->ay*sin(2*M_PI*u);
        s->yv[j]=u-(P->ay/(2*M_PI))*sin(2*M_PI*u);
        s->wny[j]=yp/s->ny; s->dy_eff[j]=yp/s->ny;
        for (int j2=0;j2<s->nyp;j2++) {
            s->Dy[j*s->nyp+j2]=Dyu[j*s->nyp+j2]/yp;
            s->Dyy[j*s->nyp+j2]=D2yu[j*s->nyp+j2]/(yp*yp) - (ypp/(yp*yp*yp))*Dyu[j*s->nyp+j2];
        }
    }
    double *uq=(double*)malloc(my*sizeof(double)); for (int q=0;q<my;q++) uq[q]=(double)q/my;
    s->By=(double*)malloc(my*s->nyp*sizeof(double)); s->BDy=(double*)malloc(my*s->nyp*sizeof(double)); s->BD2y=(double*)malloc(my*s->nyp*sizeof(double));
    s->ByT=(double*)malloc(s->nyp*my*sizeof(double)); s->BDyT=(double*)malloc(s->nyp*my*sizeof(double)); s->BD2yT=(double*)malloc(s->nyp*my*sizeof(double));
    build_fourier_all(s->ny, un, my, uq, s->By, s->BDy, s->BD2y);
    s->yq=(double*)malloc(my*sizeof(double)); s->wyq=(double*)malloc(my*sizeof(double));
    for (int q=0;q<my;q++) {
        double u=(uq[q]>0.5)?(uq[q]-1.0):uq[q];
        double yp=1.0-P->ay*cos(2*M_PI*u), ypp=2*M_PI*P->ay*sin(2*M_PI*u);
        s->yq[q]=u-(P->ay/(2*M_PI))*sin(2*M_PI*u);
        s->wyq[q]=yp/my;
        for (int j=0;j<s->nyp;j++) {
            double d1=s->BDy[q*s->nyp+j], d2=s->BD2y[q*s->nyp+j];
            s->BDy[q*s->nyp+j]  = d1/yp;
            s->BD2y[q*s->nyp+j] = d2/(yp*yp) - (ypp/(yp*yp*yp))*d1;
        }
    }
    transpose(my,s->nyp,s->By,s->ByT); transpose(my,s->nyp,s->BDy,s->BDyT); transpose(my,s->nyp,s->BD2y,s->BD2yT);
    free(un); free(Dyu); free(D2yu); free(uq);

    /* Z */
    double *tn=(double*)malloc(s->nzp*sizeof(double)), *bwz=(double*)malloc(s->nzp*sizeof(double));
    double *Dzu=(double*)malloc(s->nzp*s->nzp*sizeof(double)), *cwz=(double*)malloc(s->nzp*sizeof(double));
    cheb_lobatto_01(s->nz, tn, bwz, Dzu, cwz);
    double *tqz=(double*)malloc(mz*sizeof(double)), *wqz=(double*)malloc(mz*sizeof(double));
    gauss_legendre_01(mz, tqz, wqz);
    s->zv=(double*)malloc(s->nzp*sizeof(double)); s->w_sin=(double*)malloc(s->nzp*sizeof(double));
    s->wnz=(double*)malloc(s->nzp*sizeof(double)); s->dz_eff=(double*)malloc(s->nzp*sizeof(double));
    s->Dz=(double*)malloc(s->nzp*s->nzp*sizeof(double));
    for (int m=0;m<s->nzp;m++) {
        double t=tn[m];
        double zp=(P->sz>1e-10)?(0.5*P->L)*P->sz*cosh(P->sz*t)/sinh(P->sz):(0.5*P->L);
        s->zv[m]=(P->sz>1e-10)?(0.5*P->L)*sinh(P->sz*t)/sinh(P->sz):(0.5*P->L)*t;
        s->w_sin[m]=sin(M_PI*s->zv[m]/P->L); s->wnz[m]=cwz[m]*zp;
        for (int m2=0;m2<s->nzp;m2++) s->Dz[m*s->nzp+m2]=Dzu[m*s->nzp+m2]/zp;
    }
    for (int m=0;m<s->nzp;m++) {
        double dl=(m>0)?(s->zv[m]-s->zv[m-1]):(s->zv[1]-s->zv[0]);
        double dr=(m<s->nz)?(s->zv[m+1]-s->zv[m]):(s->zv[m]-s->zv[m-1]);
        s->dz_eff[m]=0.5*(dl+dr);
    }
    s->Bz=(double*)malloc(mz*s->nzp*sizeof(double)); s->BDz=(double*)malloc(mz*s->nzp*sizeof(double));
    s->BzT=(double*)malloc(s->nzp*mz*sizeof(double)); s->BDzT=(double*)malloc(s->nzp*mz*sizeof(double));
    build_cheb_interp(s->nz, tn, bwz, mz, tqz, s->Bz);
    mat_mul(mz, s->nzp, s->nzp, s->Bz, Dzu, s->BDz);
    s->zq=(double*)malloc(mz*sizeof(double)); s->wzq=(double*)malloc(mz*sizeof(double));
    for (int q=0;q<mz;q++) {
        double t=tqz[q];
        double zp=(P->sz>1e-10)?(0.5*P->L)*P->sz*cosh(P->sz*t)/sinh(P->sz):(0.5*P->L);
        s->zq[q]=(P->sz>1e-10)?(0.5*P->L)*sinh(P->sz*t)/sinh(P->sz):(0.5*P->L)*t;
        s->wzq[q]=wqz[q]*zp;
        for (int m=0;m<s->nzp;m++) s->BDz[q*s->nzp+m]/=zp;
    }
    transpose(mz,s->nzp,s->Bz,s->BzT); transpose(mz,s->nzp,s->BDz,s->BDzT);
    free(tn); free(bwz); free(Dzu); free(cwz); free(tqz); free(wqz);

    /* DOF mapping for scalar g(x0, y, z0):
     * z=0: g=0 (-1)
     * x0=a: g = -(delta/k)*sin(k*y)*sin(pi*z/L) (-2, FIXED!)
     * x0=0: S1 gives g(0,-y,z) = +g(0,y,z) (even in y!)
     * z=L/2: S2 gives g(x0,-y,L/2) = -g(x0,y,L/2) (odd in y! so j=0 -> 0!)
     * x0=0 & z=L/2: even AND odd => g(0,y,L/2) = 0 (-1)!
     */
    s->dof_map=(int*)malloc(s->nn*sizeof(int));
    s->g_wall=(double*)calloc(s->nn,sizeof(double));
    s->sym_src=(int*)malloc(s->nn*sizeof(int));
    s->sym_dst=(int*)malloc(s->nn*sizeof(int));
    s->sym_sgn=(int*)malloc(s->nn*sizeof(int));
    s->n_sym=0;
    int nd=0, nhy=s->ny/2;
    for (int i=0;i<=s->nx;i++)
      for (int j=0;j<s->ny;j++) {
        int jo=(s->ny-j)%s->ny;
        for (int m=0;m<=s->nz;m++) {
            int id=idN(s,i,j,m);
            if (m==0) { s->dof_map[id]=-1; continue; }
            if (i==s->nx) {
                s->dof_map[id]=-2;
                s->g_wall[id]=-(P->delta/P->k)*sin(P->k*s->yv[j])*s->w_sin[m];
                continue;
            }
            if (i==0 && m==s->nz) { s->dof_map[id]=-1; continue; }
            if (i==0) {
                /* S1: even in y */
                if (j<=nhy) s->dof_map[id]=nd++;
                else {
                    s->dof_map[id]=-3;
                    s->sym_src[s->n_sym]=idN(s,i,jo,m); s->sym_dst[s->n_sym]=id; s->sym_sgn[s->n_sym]=+1; s->n_sym++;
                }
                continue;
            }
            if (m==s->nz) {
                /* S2: odd in y */
                if (j==0) s->dof_map[id]=-1;
                else if (j<=nhy) s->dof_map[id]=nd++;
                else {
                    s->dof_map[id]=-3;
                    s->sym_src[s->n_sym]=idN(s,i,jo,m); s->sym_dst[s->n_sym]=id; s->sym_sgn[s->n_sym]=-1; s->n_sym++;
                }
                continue;
            }
            s->dof_map[id]=nd++;
        }
      }
    s->n_dofs=nd;
    s->dof_node=(int*)malloc(nd*sizeof(int));
    for (int id=0;id<s->nn;id++) if (s->dof_map[id]>=0) s->dof_node[s->dof_map[id]]=id;
    return s;
}

static void free_gen(Gen *s) {
    free(s->xv); free(s->yv); free(s->zv); free(s->w_sin);
    free(s->Dx); free(s->Dy); free(s->Dz); free(s->Dxx); free(s->Dyy);
    free(s->xq); free(s->yq); free(s->zq); free(s->wxq); free(s->wyq); free(s->wzq);
    free(s->Bx); free(s->BDx); free(s->BxT); free(s->BDxT);
    free(s->By); free(s->BDy); free(s->BD2y); free(s->ByT); free(s->BDyT); free(s->BD2yT);
    free(s->Bz); free(s->BDz); free(s->BzT); free(s->BDzT);
    free(s->dof_map); free(s->dof_node); free(s->sym_src); free(s->sym_dst); free(s->sym_sgn);
    free(s->g_wall); free(s->dx_eff); free(s->dy_eff); free(s->dz_eff);
    free(s->wnx); free(s->wny); free(s->wnz);
    free(s);
}

typedef struct {
    double *A0, *A1;        /* [nxp, nyp, mz]: Bz(g), BDz(g) */
    double *B_y, *B_yy, *B_yz; /* [nxp, my, mz] */
    double *gxy, *gxz, *gyy, *gyz; /* [mx, my, mz] */
    double *Pxy, *Pxz, *Pyy, *Pyz; /* [mx, my, mz] */
    double *T2, *T1;        /* [nxp, my, mz], [nxp, nyp, mz] */
    double *h0, *By0, *Bx0, *gyy0, *gyz0, *q0; /* cached base state for Hv */
} Work;

static Work *alloc_work(const Gen *s) {
    Work *w=(Work*)malloc(sizeof(Work));
    size_t sA=(size_t)s->nxp*s->nyp*s->mz, sB=(size_t)s->nxp*s->my*s->mz, sQ=(size_t)s->mx*s->my*s->mz;
    w->A0=(double*)malloc(sA*sizeof(double)); w->A1=(double*)malloc(sA*sizeof(double));
    w->B_y=(double*)malloc(sB*sizeof(double)); w->B_yy=(double*)malloc(sB*sizeof(double)); w->B_yz=(double*)malloc(sB*sizeof(double));
    w->gxy=(double*)malloc(sQ*sizeof(double)); w->gxz=(double*)malloc(sQ*sizeof(double));
    w->gyy=(double*)malloc(sQ*sizeof(double)); w->gyz=(double*)malloc(sQ*sizeof(double));
    w->Pxy=(double*)malloc(sQ*sizeof(double)); w->Pxz=(double*)malloc(sQ*sizeof(double));
    w->Pyy=(double*)malloc(sQ*sizeof(double)); w->Pyz=(double*)malloc(sQ*sizeof(double));
    w->T2=(double*)malloc(sB*sizeof(double)); w->T1=(double*)malloc(sA*sizeof(double));
    w->h0=(double*)malloc(sQ*sizeof(double)); w->By0=(double*)malloc(sQ*sizeof(double));
    w->Bx0=(double*)malloc(sQ*sizeof(double)); w->gyy0=(double*)malloc(sQ*sizeof(double));
    w->gyz0=(double*)malloc(sQ*sizeof(double)); w->q0=(double*)malloc(sQ*sizeof(double));
    return w;
}
static void free_work(Work *w) {
    free(w->A0); free(w->A1); free(w->B_y); free(w->B_yy); free(w->B_yz);
    free(w->gxy); free(w->gxz); free(w->gyy); free(w->gyz);
    free(w->Pxy); free(w->Pxz); free(w->Pyy); free(w->Pyz);
    free(w->h0); free(w->By0); free(w->Bx0); free(w->gyy0); free(w->gyz0); free(w->q0);
    free(w->T2); free(w->T1); free(w);
}

static void ap_z(int nx,int ny,int nz,int mz,const double *M,const double *in,double *out,int nt){
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<nx;i++) for (int j=0;j<ny;j++) {
        const double *iv=in+(size_t)(i*ny+j)*nz; double *o=out+(size_t)(i*ny+j)*mz;
        for (int q=0;q<mz;q++) { const double *r=M+q*nz; double sm=0; for (int m=0;m<nz;m++) sm+=r[m]*iv[m]; o[q]=sm; }
    }
}
static void ap_zT(int nx,int ny,int nz,int mz,const double *MT,const double *in,double *out,int add,int nt){
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<nx;i++) for (int j=0;j<ny;j++) {
        const double *iv=in+(size_t)(i*ny+j)*mz; double *o=out+(size_t)(i*ny+j)*nz;
        for (int m=0;m<nz;m++) { const double *r=MT+m*mz; double sm=0; for (int q=0;q<mz;q++) sm+=r[q]*iv[q]; o[m]=add?(o[m]+sm):sm; }
    }
}
static void ap_y(int nx,int ny,int my,int mz,const double *M,const double *in,double *out,int nt){
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<nx;i++) for (int q=0;q<my;q++) {
        const double *r=M+q*ny; double *o=out+(size_t)(i*my+q)*mz;
        for (int k=0;k<mz;k++) o[k]=0;
        for (int j=0;j<ny;j++) { double c=r[j]; const double *iv=in+(size_t)(i*ny+j)*mz; for (int k=0;k<mz;k++) o[k]+=c*iv[k]; }
    }
}
static void ap_yT(int nx,int ny,int my,int mz,const double *MT,const double *in,double *out,int add,int nt){
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<nx;i++) for (int j=0;j<ny;j++) {
        const double *r=MT+j*my; double *o=out+(size_t)(i*ny+j)*mz;
        if (!add) for (int k=0;k<mz;k++) o[k]=0;
        for (int q=0;q<my;q++) { double c=r[q]; const double *iv=in+(size_t)(i*my+q)*mz; for (int k=0;k<mz;k++) o[k]+=c*iv[k]; }
    }
}
static void ap_x(int nx,int mx,int my,int mz,const double *M,const double *in,double *out,int nt){
    size_t yz=(size_t)my*mz;
    #pragma omp parallel for num_threads(nt)
    for (int q=0;q<mx;q++) {
        const double *r=M+q*nx; double *o=out+(size_t)q*yz;
        for (size_t k=0;k<yz;k++) o[k]=0;
        for (int i=0;i<nx;i++) { double c=r[i]; const double *iv=in+(size_t)i*yz; for (size_t k=0;k<yz;k++) o[k]+=c*iv[k]; }
    }
}
static void ap_xT(int nx,int mx,int my,int mz,const double *MT,const double *in,double *out,int add,int nt){
    size_t yz=(size_t)my*mz;
    #pragma omp parallel for num_threads(nt)
    for (int i=0;i<nx;i++) {
        const double *r=MT+i*mx; double *o=out+(size_t)i*yz;
        if (!add) for (size_t k=0;k<yz;k++) o[k]=0;
        for (int q=0;q<mx;q++) { double c=r[q]; const double *iv=in+(size_t)q*yz; for (size_t k=0;k<yz;k++) o[k]+=c*iv[k]; }
    }
}

static int eval_gen(const Gen *s, const double *g, double *V_out, double *grad,
                    double *minh_out, double *volh_out, Work *w, int nt) {
    const int nxp=s->nxp, nyp=s->nyp, nzp=s->nzp, mx=s->mx, my=s->my, mz=s->mz;
    /* Forward separable transforms:
     * A0 = Bz g,  A1 = BDz g
     * B_y = BDy A0,  B_yy = BD2y A0,  B_yz = BDy A1
     * gxy = BDx B_y,  gxz = BDx (By A1)? Wait: reuse B_yy slot? No, compute By*A1 into T2!
     * gyy = Bx B_yy,  gyz = Bx B_yz
     */
    ap_z(nxp,nyp,nzp,mz,s->Bz, g,w->A0,nt);
    ap_z(nxp,nyp,nzp,mz,s->BDz,g,w->A1,nt);
    ap_y(nxp,nyp,my,mz,s->BDy, w->A0,w->B_y, nt);
    ap_y(nxp,nyp,my,mz,s->BD2y,w->A0,w->B_yy,nt);
    ap_y(nxp,nyp,my,mz,s->BDy, w->A1,w->B_yz,nt);
    ap_y(nxp,nyp,my,mz,s->By,  w->A1,w->T2,  nt); /* By * BDz g */

    ap_x(nxp,mx,my,mz,s->BDx,w->B_y, w->gxy,nt);
    ap_x(nxp,mx,my,mz,s->BDx,w->T2,  w->gxz,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_yy,w->gyy,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_yz,w->gyz,nt);

    double Vt=0.0, minh=1e300, volh=0.0;
    int bad=0;
    #pragma omp parallel for num_threads(nt) collapse(2) reduction(+:Vt,volh) reduction(min:minh) reduction(|:bad)
    for (int i=0;i<mx;i++) for (int j=0;j<my;j++) {
        double wxy=s->wxq[i]*s->wyq[j], x0=s->xq[i];
        size_t base=(size_t)(i*my+j)*mz;
        for (int m=0;m<mz;m++) {
            size_t k=base+m;
            double gxy=w->gxy[k], gxz=w->gxz[k], gyy=w->gyy[k], gyz=w->gyz[k];
            double h = 1.0 + gxy;
            double vol = wxy * s->wzq[m];
            volh += vol * h;
            if (h <= 0.0) { bad=1; if (h<minh) minh=h; continue; }
            if (h < minh) minh = h;
            double invh = 1.0 / h;
            double q = x0 - gxz;
            double By = q * invh;
            double Bx = gyz + gyy * By;
            double W = 0.5 * (Bx*Bx + By*By) * h;
            Vt += vol * W;
            if (grad) {
                /* dW/d(g_yz) = h * Bx
                 * dW/d(g_yy) = h * Bx * By
                 * dW/d(g_xz) = -By - Bx * gyy   (since dBy/dgxz = -1/h, dBx/dgxz = -gyy/h)
                 * dW/d(g_xy) = dW/dh = 0.5*(Bx^2+By^2) + h*(Bx*(-gyy*By/h) + By*(-By/h))
                 *            = 0.5*(Bx^2 - By^2) - Bx*By*gyy  = 0.5*(gyz^2 - gyy^2*By^2 - By^2)?
                 * Check: Bx*gyz - Bx*gyy*By - By^2 ... wait:
                 *   d(0.5*h*By^2)/dh = d(0.5*q^2/h)/dh = -0.5*By^2.
                 *   d(0.5*h*Bx^2)/dh = 0.5*Bx^2 + h*Bx*(-gyy*By/h) = 0.5*Bx^2 - Bx*gyy*By!
                 *   Sum = 0.5*(Bx^2 - By^2) - Bx*gyy*By!  EXACT!
                 */
                w->Pyz[k] = vol * (h * Bx);
                w->Pyy[k] = vol * (h * Bx * By);
                w->Pxz[k] = vol * (-By - Bx * gyy);
                w->Pxy[k] = vol * (0.5*(Bx*Bx - By*By) - Bx*By*gyy);
            }
        }
    }

    if (grad && !bad) {
        /* Adjoint of:
         *   gxy = BDx BDy Bz g
         *   gyy = Bx  BD2y Bz g
         *   gxz = BDx By  BDz g
         *   gyz = Bx  BDy BDz g
         */
        ap_xT(nxp,mx,my,mz,s->BDxT,w->Pxy,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->BDyT,w->T2,w->T1,0,nt);
        ap_xT(nxp,mx,my,mz,s->BxT, w->Pyy,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->BD2yT,w->T2,w->T1,1,nt);
        ap_zT(nxp,nyp,nzp,mz,s->BzT,w->T1,grad,0,nt);

        ap_xT(nxp,mx,my,mz,s->BDxT,w->Pxz,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->ByT, w->T2,w->T1,0,nt);
        ap_xT(nxp,mx,my,mz,s->BxT, w->Pyz,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->BDyT,w->T2,w->T1,1,nt);
        ap_zT(nxp,nyp,nzp,mz,s->BDzT,w->T1,grad,1,nt);
    }
    *V_out=Vt; *minh_out=minh; if (volh_out) *volh_out=volh;
    return bad?0:1;
}


static void cache_base(const Gen *s, const double *g, Work *w, int nt) {
    const int nxp=s->nxp, nyp=s->nyp, nzp=s->nzp, mx=s->mx, my=s->my, mz=s->mz;
    ap_z(nxp,nyp,nzp,mz,s->Bz, g,w->A0,nt);
    ap_z(nxp,nyp,nzp,mz,s->BDz,g,w->A1,nt);
    ap_y(nxp,nyp,my,mz,s->BDy, w->A0,w->B_y, nt);
    ap_y(nxp,nyp,my,mz,s->BD2y,w->A0,w->B_yy,nt);
    ap_y(nxp,nyp,my,mz,s->BDy, w->A1,w->B_yz,nt);
    ap_y(nxp,nyp,my,mz,s->By,  w->A1,w->T2,  nt);
    ap_x(nxp,mx,my,mz,s->BDx,w->B_y, w->gxy,nt);
    ap_x(nxp,mx,my,mz,s->BDx,w->T2,  w->gxz,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_yy,w->gyy,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_yz,w->gyz,nt);
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<mx;i++) for (int j=0;j<my;j++) {
        double x0=s->xq[i]; size_t base=(size_t)(i*my+j)*mz;
        for (int m=0;m<mz;m++) {
            size_t k=base+m;
            double h=1.0+w->gxy[k], q=x0-w->gxz[k], By=q/h, Bx=w->gyz[k]+w->gyy[k]*By;
            w->h0[k]=h; w->q0[k]=q; w->By0[k]=By; w->Bx0[k]=Bx;
            w->gyy0[k]=w->gyy[k]; w->gyz0[k]=w->gyz[k];
        }
    }
}

static void eval_hv(const Gen *s, const double *dg, double *hgrad, Work *w, int nt) {
    const int nxp=s->nxp, nyp=s->nyp, nzp=s->nzp, mx=s->mx, my=s->my, mz=s->mz;
    ap_z(nxp,nyp,nzp,mz,s->Bz, dg,w->A0,nt);
    ap_z(nxp,nyp,nzp,mz,s->BDz,dg,w->A1,nt);
    ap_y(nxp,nyp,my,mz,s->BDy, w->A0,w->B_y, nt);
    ap_y(nxp,nyp,my,mz,s->BD2y,w->A0,w->B_yy,nt);
    ap_y(nxp,nyp,my,mz,s->BDy, w->A1,w->B_yz,nt);
    ap_y(nxp,nyp,my,mz,s->By,  w->A1,w->T2,  nt);
    ap_x(nxp,mx,my,mz,s->BDx,w->B_y, w->gxy,nt);
    ap_x(nxp,mx,my,mz,s->BDx,w->T2,  w->gxz,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_yy,w->gyy,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_yz,w->gyz,nt);
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<mx;i++) for (int j=0;j<my;j++) {
        double wxy=s->wxq[i]*s->wyq[j]; size_t base=(size_t)(i*my+j)*mz;
        for (int m=0;m<mz;m++) {
            size_t k=base+m;
            double vol=wxy*s->wzq[m];
            double h=w->h0[k], q=w->q0[k], By=w->By0[k], Bx=w->Bx0[k], c=w->gyy0[k], dx_v=w->gyz0[k];
            double da=w->gxy[k], db=w->gxz[k], dc=w->gyy[k], dd=w->gyz[k];
            double dBy=(-db - By*da)/h;
            double dBx=dd + dc*By + c*dBy;
            w->Pyz[k] = vol * (da*Bx + h*dBx);
            w->Pyy[k] = vol * (-db*Bx + q*dBx);
            w->Pxz[k] = vol * (-dBy - c*dBx - Bx*dc);
            w->Pxy[k] = vol * (dx_v*dBx - (By + c*Bx)*dBy - Bx*By*dc);
        }
    }
    ap_xT(nxp,mx,my,mz,s->BDxT,w->Pxy,w->T2,0,nt);
    ap_yT(nxp,nyp,my,mz,s->BDyT,w->T2,w->T1,0,nt);
    ap_xT(nxp,mx,my,mz,s->BxT, w->Pyy,w->T2,0,nt);
    ap_yT(nxp,nyp,my,mz,s->BD2yT,w->T2,w->T1,1,nt);
    ap_zT(nxp,nyp,nzp,mz,s->BzT,w->T1,hgrad,0,nt);

    ap_xT(nxp,mx,my,mz,s->BDxT,w->Pxz,w->T2,0,nt);
    ap_yT(nxp,nyp,my,mz,s->ByT, w->T2,w->T1,0,nt);
    ap_xT(nxp,mx,my,mz,s->BxT, w->Pyz,w->T2,0,nt);
    ap_yT(nxp,nyp,my,mz,s->BDyT,w->T2,w->T1,1,nt);
    ap_zT(nxp,nyp,nzp,mz,s->BDzT,w->T1,hgrad,1,nt);
}

static void unpack_du(const Gen *s, const double *u, double *g) {
    for (int id=0;id<s->nn;id++) {
        int d=s->dof_map[id];
        if (d>=0) g[id]=u[d];
        else g[id]=0.0;
    }
    for (int k=0;k<s->n_sym;k++) g[s->sym_dst[k]]=s->sym_sgn[k]*g[s->sym_src[k]];
}

static void unpack_u(const Gen *s, const double *u, double *g) {
    for (int id=0;id<s->nn;id++) {
        int d=s->dof_map[id];
        if (d>=0) g[id]=u[d];
        else if (d==-1) g[id]=0.0;
        else if (d==-2) g[id]=s->g_wall[id];
    }
    for (int k=0;k<s->n_sym;k++) g[s->sym_dst[k]]=s->sym_sgn[k]*g[s->sym_src[k]];
}
static void pack_grad(const Gen *s, const double *gin, double *gw, double *gu) {
    memcpy(gw, gin, (size_t)s->nn*sizeof(double));
    for (int k=s->n_sym-1;k>=0;k--) {
        gw[s->sym_src[k]] += s->sym_sgn[k]*gw[s->sym_dst[k]];
        gw[s->sym_dst[k]] = 0.0;
    }
    for (int d=0;d<s->n_dofs;d++) gu[d]=gw[s->dof_node[d]];
}

static void diagnostics(const Gen *s, const double *g, const char *axis_csv, double volh) {
    int nxp=s->nxp, nyp=s->nyp, nzp=s->nzp, nn=s->nn;
    double *gx=(double*)malloc(nn*sizeof(double)), *gxy=(double*)malloc(nn*sizeof(double));
    double *gxz=(double*)malloc(nn*sizeof(double)), *gyy=(double*)malloc(nn*sizeof(double));
    double *gyz=(double*)malloc(nn*sizeof(double)), *Bx=(double*)malloc(nn*sizeof(double)), *By=(double*)malloc(nn*sizeof(double));
    double *h=(double*)malloc(nn*sizeof(double)), *jz=(double*)malloc(nn*sizeof(double));
    double *gxx=(double*)malloc(nn*sizeof(double));

    for (int i=0;i<nxp;i++) for (int j=0;j<nyp;j++) for (int m=0;m<nzp;m++) {
        double v=0; for (int i2=0;i2<nxp;i2++) v+=s->Dx[i*nxp+i2]*g[idN(s,i2,j,m)];
        gx[idN(s,i,j,m)]=v;
    }
    for (int i=0;i<nxp;i++) for (int j=0;j<nyp;j++) for (int m=0;m<nzp;m++) {
        double vy=0, vyy=0, vz=0, vxx=0;
        for (int j2=0;j2<nyp;j2++) { int k=idN(s,i,j2,m); vy+=s->Dy[j*nyp+j2]*gx[k]; vyy+=s->Dyy[j*nyp+j2]*g[k]; }
        for (int m2=0;m2<nzp;m2++) vz+=s->Dz[m*nzp+m2]*gx[idN(s,i,j,m2)];
        for (int i2=0;i2<nxp;i2++) vxx+=s->Dx[i*nxp+i2]*gx[idN(s,i2,j,m)];
        int id=idN(s,i,j,m);
        gxy[id]=vy; gxz[id]=vz; gyy[id]=vyy; gxx[id]=vxx;
        double gyz_v=0;
        for (int j2=0;j2<nyp;j2++) {
            double gz=0; for (int m2=0;m2<nzp;m2++) gz+=s->Dz[m*nzp+m2]*g[idN(s,i,j2,m2)];
            gyz_v+=s->Dy[j*nyp+j2]*gz;
        }
        gyz[id]=gyz_v;
        h[id]=1.0+vy;
        By[id]=(s->xv[i]-vz)/h[id];
        Bx[id]=gyz_v+vyy*By[id];
    }

    /* Exact j_z = (1/h)*dBy/dx0 - (gyy/h)*dBy/dy - (dBx/dy - (gyy/h)*dBx/dx0)? Wait:
     * dx = (1/h) d_x0, dy|_x = d_y - (gyy/h) d_x0!
     * Check: d_x B_y = (1/h) dB_y/dx0!  d_y|_x B_x = dB_x/dy - (gyy/h) dB_x/dx0!
     * Wait check delta=0: h=1, gyy=0, B_y=x0, B_x=0 => j_z = 1!
     * Check z=0: h=1, gyy=0, B_y=x0-g_xz, B_x=g_yz => j_z = 1 - g_xxz - g_yyz!
     */
    double jsum=0,jsum2=0,jmax_g=0,minhn=1e300;
    double *jz_ax=(double*)malloc(nzp*sizeof(double)), *h_ax=(double*)malloc(nzp*sizeof(double));
    double *cxx_ax=(double*)malloc(nzp*sizeof(double));
    double *Bx_x0=(double*)malloc(nn*sizeof(double)), *By_x0=(double*)malloc(nn*sizeof(double));
    double *Bx_y=(double*)malloc(nn*sizeof(double)), *By_y=(double*)malloc(nn*sizeof(double));
    for (int i=0;i<nxp;i++) for (int j=0;j<nyp;j++) for (int m=0;m<nzp;m++) {
        int id=idN(s,i,j,m);
        if (h[id]<minhn) minhn=h[id];
        double bx_x=0, by_x=0, bx_y=0, by_y=0;
        for (int i2=0;i2<nxp;i2++) { double d=s->Dx[i*nxp+i2]; int k=idN(s,i2,j,m); bx_x+=d*Bx[k]; by_x+=d*By[k]; }
        for (int j2=0;j2<nyp;j2++) { double d=s->Dy[j*nyp+j2]; int k=idN(s,i,j2,m); bx_y+=d*Bx[k]; by_y+=d*By[k]; }
        Bx_x0[id]=bx_x; By_x0[id]=by_x; Bx_y[id]=bx_y; By_y[id]=by_y;
        /* Exact Eulerian j_z = dBy/dx - dBx/dy (note dx|_y = (1/h) d_x0, dy|_x = d_y - (gyy/h) d_x0)! */
        double invh=1.0/h[id];
        /* Check Jacobian of (x0,y) -> (x,y):
         *   x_x0 = 1 + g_xy = h,  x_y = g_yy,  y_x0 = 0,  y_y = 1.
         * Inverse:
         *   d/dx = (1/h) d/dx0
         *   d/dy|_x = d/dy|_x0 - (g_yy/h) d/dx0 !
         */
        jz[id] = invh*by_x - (bx_y - (gyy[id]*invh)*bx_x);
        if (fabs(jz[id])>jmax_g) jmax_g=fabs(jz[id]);
    }
    for (int m=0;m<nzp;m++) {
        int id=idN(s,0,0,m);
        jz_ax[m]=jz[id]; h_ax[m]=h[id]; cxx_ax[m]=gxx[id];
        jsum+=jz[id]; jsum2+=jz[id]*jz[id];
    }
    double jmean=jsum/nzp, jstd=sqrt(fmax(0.0,jsum2/nzp-jmean*jmean));

    /* Exact RMHD equilibrium residual: B . grad j_z = 0 ! (interior i>0, i<nx, m>0, m<nz) */
    double r_l2=0, r_max=0; int r_cnt=0;
    for (int i=1;i<s->nx;i++) for (int j=0;j<nyp;j++) for (int m=1;m<s->nz;m++) {
        int id=idN(s,i,j,m);
        double djdx0=0, djdy=0, djdz=0;
        for (int i2=0;i2<nxp;i2++) djdx0+=s->Dx[i*nxp+i2]*jz[idN(s,i2,j,m)];
        for (int j2=0;j2<nyp;j2++) djdy+=s->Dy[j*nyp+j2]*jz[idN(s,i,j2,m)];
        for (int m2=0;m2<nzp;m2++) djdz+=s->Dz[m*nzp+m2]*jz[idN(s,i,j,m2)];
        /* In (x0, y, z) coords:
         *   B . grad = B_x * d_x + B_y * d_y|_x + d_z|_{x,y}
         * Even simpler: in (x0, y, z) coords, B . grad = (dy/dz)|_{x0,y0} d_y + B_y*h*d_y? Wait:
         *   B_0 . grad = x0 d/dy0 + d/dz|_{x0,y0} = ((x0 - g_xz)/h) d/dy + d/dz|_{x0,y} = B_y d/dy + d/dz!
         */
        double res = By[id]*djdy + djdz;
        r_l2 += res*res; r_cnt++;
        if (fabs(res)>r_max) r_max=fabs(res);
    }
    r_l2 = sqrt(r_l2/fmax(1,r_cnt));

    /* Spectral tail of g(x0, y, L/2) and h(0,0,z) */
    double xt=0, yt=0, zt=0;
    for (int km=s->nx-1;km<=s->nx;km++) {
        double ck=0; for (int i=0;i<=s->nx;i++) ck+=((i==0||i==s->nx)?0.5:1.0)*g[idN(s,i,1,s->nz)]*cos(M_PI*km*i/s->nx);
        ck*=(km==s->nx?1.0:2.0)/s->nx; xt=fmax(xt,fabs(ck));
    }
    for (int km=(s->ny-1)/2-1;km<=(s->ny-1)/2;km++) {
        double sk=0; for (int j=0;j<s->ny;j++) sk+=g[idN(s,s->nx/2,j,s->nz)]*sin(2*M_PI*km*j/s->ny);
        yt=fmax(yt,fabs(sk*2.0/s->ny));
    }
    for (int km=s->nz-1;km<=s->nz;km++) {
        double ck=0; for (int m=0;m<=s->nz;m++) ck+=((m==0||m==s->nz)?0.5:1.0)*h_ax[m]*cos(M_PI*km*m/s->nz);
        ck*=(km==s->nz?1.0:2.0)/s->nz; zt=fmax(zt,fabs(ck));
    }

    /* Midplane dx/dx0 = h(0,0,L/2) = 1 + g_xy(0,0,L/2) */
    if (axis_csv) {
        FILE *f=fopen(axis_csv,"w");
        if (f) {
            fprintf(f,"z,h_axis,dx_dx0,dy_dy0,g_xx,jz_axis\n");
            for (int m=0;m<nzp;m++) fprintf(f,"%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                s->zv[m],h_ax[m],h_ax[m],1.0/h_ax[m],cxx_ax[m],jz_ax[m]);
            fclose(f);
        }
    }

    printf("SUMMARY L=%.4f delta=%.4f (%d,%d,%d)->(%d,%d,%d) sx=%.2f ay=%.2f sz=%.2f | "
           "volErr=%.2e min_h=%.6f min_hn=%.6f | j_ax=%.8f+-%.2e (z0=%.8f zm=%.8f) | "
           "h_mid=%.6f max_jz=%.5f | BgradJ_rms=%.2e BgradJ_max=%.2e tail=(%.2e,%.2e,%.2e) dmin=(%.2e,%.2e,%.2e)\n",
           s->L, s->delta, s->nx, s->ny, s->nz, s->mx, s->my, s->mz, s->sx, s->ay, s->sz,
           fabs(volh-s->vol_exact)/s->vol_exact, h_ax[s->nz], minhn,
           jmean, jstd, jz_ax[0], jz_ax[s->nz], h_ax[s->nz], jmax_g,
           r_l2, r_max, xt, yt, zt,
           s->xv[1]-s->xv[0], s->yv[1]-s->yv[0], s->zv[1]-s->zv[0]);

    free(gx); free(gxy); free(gxz); free(gyy); free(gyz); free(gxx);
    free(Bx); free(By); free(h); free(jz);
    free(jz_ax); free(h_ax); free(cxx_ax);
    free(Bx_x0); free(By_x0); free(Bx_y); free(By_y);
}

static void save_sol(const char *path, const Gen *s, const double *g) {
    FILE *f=fopen(path,"wb"); if (!f) { perror(path); return; }
    int hdr[4]={s->nx,s->ny,s->nz,2};
    double dhr[7]={s->a,s->k,s->delta,s->L,s->sx,s->ay,s->sz};
    fwrite(hdr,sizeof(int),4,f); fwrite(dhr,sizeof(double),7,f);
    fwrite(s->xv,sizeof(double),s->nxp,f); fwrite(s->yv,sizeof(double),s->nyp,f); fwrite(s->zv,sizeof(double),s->nzp,f);
    fwrite(g,sizeof(double),s->nn,f); fclose(f);
}

static int load_interp(const char *path, const Gen *s, double *gout) {
    FILE *f=fopen(path,"rb"); if (!f) return 0;
    int hdr[4]; double dhr[7];
    if (fread(hdr,sizeof(int),4,f)!=4 || fread(dhr,sizeof(double),7,f)!=7) { fclose(f); return 0; }
    int ox=hdr[0], oy=hdr[1], oz=hdr[2];
    double oa=dhr[0], oL=dhr[3], osx=dhr[4], oay=dhr[5], osz=dhr[6];
    int oxp=ox+1, oyp=oy, ozp=oz+1, on=oxp*oyp*ozp;
    double *oxv=(double*)malloc(oxp*sizeof(double)), *oyv=(double*)malloc(oyp*sizeof(double)), *ozv=(double*)malloc(ozp*sizeof(double));
    double *og=(double*)malloc(on*sizeof(double));
    if (fread(oxv,sizeof(double),oxp,f)!=(size_t)oxp || fread(oyv,sizeof(double),oyp,f)!=(size_t)oyp ||
        fread(ozv,sizeof(double),ozp,f)!=(size_t)ozp || fread(og,sizeof(double),on,f)!=(size_t)on) {
        fclose(f); free(oxv); free(oyv); free(ozv); free(og); return 0;
    }
    fclose(f);
    (void)oa; (void)oL;

    /* Invert 1D smooth monotone maps analytically to get old computational coords (t_x, u_y, t_z)
     * corresponding to each new physical point (xv[i]/a, yv[j], zv[m]/L) -- EXACT spectral prolongation!
     */
    double *os=(double*)malloc(oxp*sizeof(double)), *obwx=(double*)malloc(oxp*sizeof(double));
    for (int i=0;i<=ox;i++) { os[i]=0.5*(1-cos(M_PI*i/ox)); obwx[i]=((i&1)?-1.0:1.0)*((i==0||i==ox)?0.5:1.0); }
    double *otx=(double*)malloc(s->nxp*sizeof(double));
    for (int i=0;i<s->nxp;i++) {
        double r=s->xv[i]/s->a;
        otx[i]=(osx>1e-10)?(asinh(r*sinh(osx))/osx):r;
    }
    double *Px=(double*)malloc(s->nxp*oxp*sizeof(double));
    build_cheb_interp(ox, os, obwx, s->nxp, otx, Px);

    double *ou=(double*)malloc(oyp*sizeof(double)), *ntu=(double*)malloc(s->nyp*sizeof(double));
    for (int j=0;j<oyp;j++) ou[j]=(double)j/oyp;
    for (int j=0;j<s->nyp;j++) {
        /* Invert y = u - (oay/(2pi))*sin(2pi u) via Newton */
        double y=s->yv[j], u=y;
        for (int it=0;it<20;it++) {
            double ff = u - (oay/(2*M_PI))*sin(2*M_PI*u) - y;
            double fp = 1.0 - oay*cos(2*M_PI*u);
            u -= ff/fp;
        }
        if (u<0) u+=1.0; if (u>=1.0) u-=1.0;
        ntu[j]=u;
    }
    double *Py=(double*)malloc(s->nyp*oyp*sizeof(double)), *dummy=(double*)malloc(s->nyp*oyp*sizeof(double)), *dummy2=(double*)malloc(s->nyp*oyp*sizeof(double));
    build_fourier_all(oyp, ou, s->nyp, ntu, Py, dummy, dummy2);
    free(dummy); free(dummy2);

    double *ot=(double*)malloc(ozp*sizeof(double)), *obwz=(double*)malloc(ozp*sizeof(double));
    for (int m=0;m<=oz;m++) { ot[m]=0.5*(1-cos(M_PI*m/oz)); obwz[m]=((m&1)?-1.0:1.0)*((m==0||m==oz)?0.5:1.0); }
    double *ntz=(double*)malloc(s->nzp*sizeof(double));
    for (int m=0;m<s->nzp;m++) {
        double r=s->zv[m]/(0.5*s->L);
        ntz[m]=(osz>1e-10)?(asinh(r*sinh(osz))/osz):r;
    }
    double *Pz=(double*)malloc(s->nzp*ozp*sizeof(double));
    build_cheb_interp(oz, ot, obwz, s->nzp, ntz, Pz);

    /* Separable apply: og [oxp,oyp,ozp] -> tmp1 [oxp,oyp,nzp] -> tmp2 [oxp,nyp,nzp] -> gout [nxp,nyp,nzp] */
    double *tmp1=(double*)malloc((size_t)oxp*oyp*s->nzp*sizeof(double));
    double *tmp2=(double*)malloc((size_t)oxp*s->nyp*s->nzp*sizeof(double));
    ap_z(oxp, oyp, ozp, s->nzp, Pz, og, tmp1, 1);
    ap_y(oxp, oyp, s->nyp, s->nzp, Py, tmp1, tmp2, 1);
    ap_x(oxp, s->nxp, s->nyp, s->nzp, Px, tmp2, gout, 1);

    free(oxv); free(oyv); free(ozv); free(og);
    free(os); free(obwx); free(otx); free(Px);
    free(ou); free(ntu); free(Py);
    free(ot); free(obwz); free(ntz); free(Pz);
    free(tmp1); free(tmp2);
    return 1;
}

static void init_guess(const Gen *s, double *g) {
    for (int i=0;i<s->nxp;i++) for (int j=0;j<s->nyp;j++) for (int m=0;m<s->nzp;m++) {
        g[idN(s,i,j,m)] = -(s->delta/s->k)*(sinh(s->k*s->xv[i])/sinh(s->k*s->a))*sin(s->k*s->yv[j])*s->w_sin[m];
    }
}

static double dot(int n, const double *a, const double *b) { double r=0; for (int i=0;i<n;i++) r+=a[i]*b[i]; return r; }

static double solve_lbfgs(Gen *s, double *gfield, const Params *P, int verbose) {
    int n=s->n_dofs, nn=s->nn, M=P->m_lbfgs, nt=P->n_threads;
    Work *wk=alloc_work(s);
    double *u=(double*)malloc(n*sizeof(double)), *un=(double*)malloc(n*sizeof(double));
    double *g=(double*)malloc(n*sizeof(double)), *gn=(double*)malloc(n*sizeof(double));
    double *dir=(double*)malloc(n*sizeof(double)), *q=(double*)malloc(n*sizeof(double));
    double *sq=(double*)malloc(n*sizeof(double));
    double *gf=(double*)malloc(nn*sizeof(double)), *gw=(double*)malloc(nn*sizeof(double)), *gt=(double*)malloc(nn*sizeof(double));
    double **S=(double**)malloc(M*sizeof(double*)), **Y=(double**)malloc(M*sizeof(double*));
    double *rho=(double*)calloc(M,sizeof(double)), *al=(double*)calloc(M,sizeof(double));
    for (int i=0;i<M;i++) { S[i]=(double*)calloc(n,sizeof(double)); Y[i]=(double*)calloc(n,sizeof(double)); }

    /* Biharmonic-like diagonal scale for g: d^2/dy^2 + x0^2 d^4/dy^4 + d^2/dx0^2 d^2/dz^2! */
    for (int d=0;d<n;d++) {
        int id=s->dof_node[d], m=id%s->nzp, j=(id/s->nzp)%s->nyp, i=id/(s->nyp*s->nzp);
        double vol=s->wnx[i]*s->wny[j]*s->wnz[m];
        double dx=s->dx_eff[i], dy=s->dy_eff[j], dz=s->dz_eff[m], x0=s->xv[i];
        double hd = vol * (1.0/(dy*dy*dz*dz) + 1.0/(dx*dx*dz*dz) + x0*x0/(dy*dy*dy*dy) + x0*x0/(dx*dx*dy*dy));
        sq[d] = 1.0 / sqrt(fmax(hd, 1e-18));
    }

    for (int d=0;d<n;d++) u[d]=gfield[s->dof_node[d]];
    unpack_u(s,u,gfield);
    double V=0, minh=0, volh=0;
    if (!eval_gen(s,gfield,&V,gf,&minh,&volh,wk,nt)) {
        fprintf(stderr,"ERROR: init minh=%.6g <= 0!\n",minh); exit(2);
    }
    pack_grad(s,gf,gw,g);
    double g0=sqrt(dot(n,g,g));
    if (verbose) {
        printf("  [init] ndofs=%d nn=%d nq=%d V=%.12e |g|_2=%.3e minh=%.6f volErr=%.2e\n",
               n, nn, s->nq, V, g0, minh, fabs(volh-s->vol_exact)/s->vol_exact);
        fflush(stdout);
    }

    int head=0, hist=0; double t0=omp_get_wtime();
    for (int it=1;it<=P->max_iter;it++) {
        double gnorm=sqrt(dot(n,g,g));
        if (gnorm <= P->gtol) {
            if (verbose) printf("  [conv it=%d %.1fs] V=%.12e |g|_2=%.3e minh=%.6f\n", it-1, omp_get_wtime()-t0, V, gnorm, minh);
            break;
        }
        for (int d=0;d<n;d++) q[d]=sq[d]*g[d];
        for (int k=0;k<hist;k++) {
            int idx=(head-1-k+M)%M; al[idx]=rho[idx]*dot(n,S[idx],q);
            double a_k=al[idx]; for (int d=0;d<n;d++) q[d]-=a_k*Y[idx][d];
        }
        double gk=1.0;
        if (hist>0) { int l=(head-1+M)%M; double yy=dot(n,Y[l],Y[l]), sy=dot(n,S[l],Y[l]); if (yy>1e-30 && sy>0) gk=sy/yy; }
        for (int d=0;d<n;d++) dir[d]=gk*q[d];
        for (int k=hist-1;k>=0;k--) {
            int idx=(head-1-k+M)%M; double be=rho[idx]*dot(n,Y[idx],dir), df=al[idx]-be;
            for (int d=0;d<n;d++) dir[d]+=S[idx][d]*df;
        }
        double gTd=0; for (int d=0;d<n;d++) { dir[d]=-sq[d]*dir[d]; gTd+=g[d]*dir[d]; }
        if (gTd>=0 || !isfinite(gTd)) {
            hist=0; head=0; gTd=0;
            for (int d=0;d<n;d++) { dir[d]=-sq[d]*sq[d]*g[d]; gTd+=g[d]*dir[d]; }
        }
        double step=1.0, Vt=0, mht=0, vht=0; int ok=0;
        for (int ls=0;ls<60;ls++) {
            for (int d=0;d<n;d++) un[d]=u[d]+step*dir[d];
            unpack_u(s,un,gt);
            if (eval_gen(s,gt,&Vt,NULL,&mht,&vht,wk,nt) && isfinite(Vt) && Vt <= V + 1e-4*step*gTd) { ok=1; break; }
            step*=0.5;
        }
        if (!ok && hist>0) {
            hist=0; head=0; gTd=0;
            for (int d=0;d<n;d++) { dir[d]=-sq[d]*sq[d]*g[d]; gTd+=g[d]*dir[d]; }
            step=1.0;
            for (int ls=0;ls<60;ls++) {
                for (int d=0;d<n;d++) un[d]=u[d]+step*dir[d];
                unpack_u(s,un,gt);
                if (eval_gen(s,gt,&Vt,NULL,&mht,&vht,wk,nt) && isfinite(Vt) && Vt <= V + 1e-4*step*gTd) { ok=1; break; }
                step*=0.5;
            }
        }
        if (!ok || step < 1e-12) {
            if (verbose) printf("  [stop ls it=%d %.1fs] V=%.12e |g|_2=%.3e minh=%.6f\n", it, omp_get_wtime()-t0, V, gnorm, minh);
            break;
        }
        memcpy(gfield,gt,(size_t)nn*sizeof(double));
        eval_gen(s,gfield,&V,gf,&minh,&volh,wk,nt);
        pack_grad(s,gf,gw,gn);
        double sy=0;
        for (int d=0;d<n;d++) {
            double sd=(un[d]-u[d])/sq[d], yd=sq[d]*(gn[d]-g[d]);
            S[head][d]=sd; Y[head][d]=yd; sy+=sd*yd;
        }
        if (sy>1e-30) { rho[head]=1.0/sy; head=(head+1)%M; if (hist<M) hist++; }
        memcpy(u,un,n*sizeof(double)); memcpy(g,gn,n*sizeof(double));
        if (verbose && (it==1 || it%200==0 || it==P->max_iter)) {
            printf("  it=%5d t=%5.1fs V=%.12e |g|_2=%.3e step=%.2e minh=%.5f\n",
                   it, omp_get_wtime()-t0, V, gnorm, step, minh);
            fflush(stdout);
        }
    }
    free_work(wk); free(u); free(un); free(g); free(gn); free(dir); free(q); free(sq); free(gf); free(gw); free(gt);
    for (int i=0;i<M;i++) { free(S[i]); free(Y[i]); } free(S); free(Y); free(rho); free(al);
    return volh;
}


static void build_diag_precond(const Gen *s, const Work *w, double *invM, int nt) {
    /* Diagonal weighting aware of 1/h^2 near current sheet + Cheb/Fourier scaling */
    int n=s->n_dofs, nxp=s->nxp, nyp=s->nyp, nzp=s->nzp, mx=s->mx, my=s->my, mz=s->mz;
    double *h_node=(double*)calloc(s->nn,sizeof(double));
    /* Actually estimate min_h around each node by simple quadrature energy density scale:
     * Approximate diagonal of H via 1/h_avg near (i,j,m) using nodal B_x, B_y? Simpler:
     * Project (1 + 1/h^2) via separable abs-squared matrices? Even cleaner: exact biharmonic
     * with local 1/h_min weight from cached h0!
     */
    double *ht=(double*)malloc((size_t)nxp*nyp*mz*sizeof(double));
    double *hy=(double*)malloc((size_t)nxp*nyp*mz*sizeof(double));
    (void)ht; (void)hy; (void)nt;
    /* Exact diagonal approximation on each node from local dx,dy,dz and closest h0 */
    double min_h_all=1.0;
    for (size_t k=0;k<(size_t)mx*my*mz;k++) if (w->h0[k]<min_h_all) min_h_all=w->h0[k];
    free(h_node);
    /* Wait: compute exact h_scale(i,j,m) = 1.0 / fmax(h_at_nearest_q, 1e-4) */
    for (int d=0;d<n;d++) {
        int id=s->dof_node[d], m=id%nzp, j=(id/nzp)%nyp, i=id/(nyp*nzp);
        double x0=s->xv[i], y=s->yv[j], z=s->zv[m];
        /* nearest q indices (monotone grids) */
        int qi=0; while (qi<mx-1 && fabs(s->xq[qi+1]-x0)<fabs(s->xq[qi]-x0)) qi++;
        int qj=0; while (qj<my-1 && fabs(s->yq[qj+1]-y)<fabs(s->yq[qj]-y)) qj++;
        int qm=0; while (qm<mz-1 && fabs(s->zq[qm+1]-z)<fabs(s->zq[qm]-z)) qm++;
        size_t k=(size_t)(qi*my+qj)*mz+qm;
        double hloc=fmax(w->h0[k], 1e-4), Bx=w->Bx0[k], By=w->By0[k], c=w->gyy0[k];
        double vol=s->wnx[i]*s->wny[j]*s->wnz[m];
        double dx=s->dx_eff[i], dy=s->dy_eff[j], dz=s->dz_eff[m];
        double q=w->q0[k];
        /* Exact coefficients of d^2W/d(g_xy,g_xz,g_yy,g_yz)^2 diagonal! */
        double Haa = (By*By*(1+c*c) + 2*c*Bx*By)/hloc;
        double Hbb = (1.0 + c*c)/hloc;
        double Hcc = q*q/hloc;
        double Hdd = hloc;
        double hd = vol * (
            Haa/(dx*dx*dy*dy) +
            Hbb/(dx*dx*dz*dz) +
            Hcc/(dy*dy*dy*dy) +
            Hdd/(dy*dy*dz*dz)
        );
        invM[d] = 1.0 / fmax(hd, 1e-18);
    }
    (void)min_h_all;
}

static double solve_newton_cg(Gen *s, double *gfield, const Params *P, int verbose, double *V_final, double *gnorm_final) {
    int n=s->n_dofs, nn=s->nn, nt=P->n_threads;
    Work *wk=alloc_work(s);
    double *u=(double*)malloc(n*sizeof(double)), *un=(double*)malloc(n*sizeof(double));
    double *g=(double*)malloc(n*sizeof(double)), *gf=(double*)malloc(nn*sizeof(double)), *gw=(double*)malloc(nn*sizeof(double));
    double *gt=(double*)malloc(nn*sizeof(double)), *dgt=(double*)malloc(nn*sizeof(double)), *hgf=(double*)malloc(nn*sizeof(double));
    double *p=(double*)malloc(n*sizeof(double)), *r=(double*)malloc(n*sizeof(double)), *z=(double*)malloc(n*sizeof(double));
    double *d=(double*)malloc(n*sizeof(double)), *Hd=(double*)malloc(n*sizeof(double)), *invM=(double*)malloc(n*sizeof(double));

    for (int i=0;i<n;i++) u[i]=gfield[s->dof_node[i]];
    unpack_u(s,u,gfield);
    double V=0, minh=0, volh=0;
    if (!eval_gen(s,gfield,&V,gf,&minh,&volh,wk,nt)) {
        fprintf(stderr,"ERROR: init minh=%.6g <= 0!\n",minh); exit(2);
    }
    pack_grad(s,gf,gw,g);
    double gnorm=sqrt(dot(n,g,g));
    double t0=omp_get_wtime();
    if (verbose) {
        printf("  [nt-init] ndofs=%d nn=%d nq=%d V=%.14e |g|_2=%.3e minh=%.6f volErr=%.2e\n",
               n, nn, s->nq, V, gnorm, minh, fabs(volh-s->vol_exact)/s->vol_exact);
        fflush(stdout);
    }

    int total_cg=0;
    for (int it=1; it<=P->max_iter; it++) {
        if (gnorm <= P->gtol) {
            if (verbose) printf("  [nt-conv it=%d cg=%d %.1fs] V=%.14e |g|_2=%.3e minh=%.6f\n", it-1, total_cg, omp_get_wtime()-t0, V, gnorm, minh);
            break;
        }
        cache_base(s, gfield, wk, nt);
        build_diag_precond(s, wk, invM, nt);
        /* Steihaug / Truncated Newton-CG with Eisenstat-Walker forcing term */
        double eta = fmin(P->cgtol, fmax(1e-7, sqrt(gnorm)));
        if (gnorm < 1e-4) eta = fmin(eta, 1e-3);
        double r_target = eta * gnorm;
        /* Actually use preconditioned residual norm rz for stopping? Check true ||r||_2! */
        for (int i=0;i<n;i++) { p[i]=0.0; r[i]=-g[i]; z[i]=invM[i]*r[i]; d[i]=z[i]; }
        double rz = dot(n,r,z);
        int cg_it=0, neg_curv=0;
        double min_rayleigh=1e300;
        for (cg_it=1; cg_it<=P->cg_max; cg_it++) {
            unpack_du(s, d, dgt);
            eval_hv(s, dgt, hgf, wk, nt);
            pack_grad(s, hgf, gw, Hd);
            double dHd = dot(n, d, Hd), dd = dot(n, d, d);
            double ray = (dd>0)?(dHd/dd):0.0;
            if (ray < min_rayleigh) min_rayleigh = ray;
            if (dHd <= 1e-18 * fmax(dd, 1e-30) || !isfinite(dHd)) {
                neg_curv = 1;
                if (cg_it == 1) {
                    /* steepest preconditioned descent */
                    for (int i=0;i<n;i++) p[i] = -invM[i]*g[i];
                }
                break;
            }
            double alpha = rz / dHd;
            for (int i=0;i<n;i++) { p[i] += alpha * d[i]; r[i] -= alpha * Hd[i]; }
            double rnorm = sqrt(dot(n,r,r));
            if (rnorm <= r_target) break;
            for (int i=0;i<n;i++) z[i] = invM[i] * r[i];
            double rz_new = dot(n,r,z);
            double beta = rz_new / rz;
            for (int i=0;i<n;i++) d[i] = z[i] + beta * d[i];
            rz = rz_new;
        }
        total_cg += cg_it;
        double gTp = dot(n,g,p);
        if (gTp >= 0 || !isfinite(gTp)) {
            for (int i=0;i<n;i++) p[i] = -invM[i]*g[i];
            gTp = dot(n,g,p);
        }
        /* Armijo line search maintaining minh > 0 */
        double step=1.0, Vt=0, mht=0, vht=0; int ok=0;
        for (int ls=0;ls<60;ls++) {
            for (int i=0;i<n;i++) un[i] = u[i] + step*p[i];
            unpack_u(s, un, gt);
            if (eval_gen(s, gt, &Vt, NULL, &mht, &vht, wk, nt) && isfinite(Vt) && Vt <= V + 1e-4*step*gTp) { ok=1; break; }
            step *= 0.5;
        }
        if (!ok || step < 1e-13) {
            if (verbose) printf("  [nt-stop ls it=%d cg=%d %.1fs] V=%.14e |g|_2=%.3e minh=%.6f\n", it, total_cg, omp_get_wtime()-t0, V, gnorm, minh);
            break;
        }
        memcpy(u, un, n*sizeof(double));
        memcpy(gfield, gt, (size_t)nn*sizeof(double));
        eval_gen(s, gfield, &V, gf, &minh, &volh, wk, nt);
        pack_grad(s, gf, gw, g);
        gnorm = sqrt(dot(n,g,g));
        if (verbose) {
            printf("  nt=%3d cg=%4d%s t=%5.1fs V=%.14e |g|_2=%.3e step=%.2e minh=%.6f lmin=%.2e\n",
                   it, cg_it, neg_curv?"*":" ", omp_get_wtime()-t0, V, gnorm, step, minh, min_rayleigh);
            fflush(stdout);
        }
    }
    *V_final = V; *gnorm_final = gnorm;
    free_work(wk); free(u); free(un); free(g); free(gf); free(gw); free(gt); free(dgt); free(hgf);
    free(p); free(r); free(z); free(d); free(Hd); free(invM);
    return volh;
}

int main(int argc, char **argv) {
    Params P = { .a=0.25, .k=2*M_PI, .delta=0.05, .L=6.0, .sx=1.5, .ay=0.0, .sz=0.5, .over=2.0,
                 .nx=20, .ny=13, .nz=12, .max_iter=3000, .m_lbfgs=40, .gtol=1e-11, .n_threads=4, .newton=0, .cg_max=400, .pre_lbfgs=0, .cgtol=0.1 };
    const char *init_path=NULL, *save_path=NULL, *axis_csv=NULL;
    int verbose=1, test_grad=0, test_hv=0;
    for (int i=1;i<argc;i++) {
        if (!strcmp(argv[i],"-L") && i+1<argc) P.L=atof(argv[++i]);
        else if (!strcmp(argv[i],"-delta") && i+1<argc) P.delta=atof(argv[++i]);
        else if (!strcmp(argv[i],"-nx") && i+1<argc) P.nx=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-ny") && i+1<argc) P.ny=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-nz") && i+1<argc) P.nz=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-over") && i+1<argc) P.over=atof(argv[++i]);
        else if (!strcmp(argv[i],"-sx") && i+1<argc) P.sx=atof(argv[++i]);
        else if (!strcmp(argv[i],"-ay") && i+1<argc) P.ay=atof(argv[++i]);
        else if (!strcmp(argv[i],"-sz") && i+1<argc) P.sz=atof(argv[++i]);
        else if (!strcmp(argv[i],"-maxit") && i+1<argc) P.max_iter=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-m") && i+1<argc) P.m_lbfgs=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-gtol") && i+1<argc) P.gtol=atof(argv[++i]);
        else if (!strcmp(argv[i],"-nt") && i+1<argc) P.n_threads=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-init") && i+1<argc) init_path=argv[++i];
        else if (!strcmp(argv[i],"-save") && i+1<argc) save_path=argv[++i];
        else if (!strcmp(argv[i],"-axis") && i+1<argc) axis_csv=argv[++i];
        else if (!strcmp(argv[i],"-q")) verbose=0;
        else if (!strcmp(argv[i],"-testgrad")) test_grad=1;
        else if (!strcmp(argv[i],"-testhv")) test_hv=1;
        else if (!strcmp(argv[i],"-newton")) P.newton=1;
        else if (!strcmp(argv[i],"-cgmax") && i+1<argc) P.cg_max=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-cgtol") && i+1<argc) P.cgtol=atof(argv[++i]);
        else if (!strcmp(argv[i],"-pre") && i+1<argc) P.pre_lbfgs=atoi(argv[++i]);
        else { fprintf(stderr,"Unknown arg: %s\n",argv[i]); return 1; }
    }
    Gen *s=create_gen(&P);
    double *gfield=(double*)calloc(s->nn,sizeof(double));
    if (init_path && load_interp(init_path,s,gfield)) { if (verbose) printf("Loaded %s\n",init_path); }
    else init_guess(s,gfield);
    double *u0=(double*)malloc(s->n_dofs*sizeof(double));
    for (int d=0;d<s->n_dofs;d++) u0[d]=gfield[s->dof_node[d]];
    unpack_u(s,u0,gfield); free(u0);

    if (test_grad) {
        Work *wk=alloc_work(s);
        double *gf=(double*)malloc(s->nn*sizeof(double)), *gw=(double*)malloc(s->nn*sizeof(double));
        double *g=(double*)malloc(s->n_dofs*sizeof(double)), *u=(double*)malloc(s->n_dofs*sizeof(double)), *u2=(double*)malloc(s->n_dofs*sizeof(double));
        double *gt=(double*)malloc(s->nn*sizeof(double));
        for (int d=0;d<s->n_dofs;d++) u[d]=gfield[s->dof_node[d]];
        double V0, mh, vh; eval_gen(s,gfield,&V0,gf,&mh,&vh,wk,1); pack_grad(s,gf,gw,g);
        printf("  volErr=%.2e\n", fabs(vh-s->vol_exact)/s->vol_exact);
        double maxr=0;
        for (int t=0;t<20;t++) {
            int d=(t*(s->n_dofs/20+1))%s->n_dofs; double eps=1e-7;
            memcpy(u2,u,s->n_dofs*sizeof(double)); u2[d]+=eps; unpack_u(s,u2,gt);
            double Vp; eval_gen(s,gt,&Vp,NULL,&mh,NULL,wk,1);
            u2[d]-=2*eps; unpack_u(s,u2,gt);
            double Vm; eval_gen(s,gt,&Vm,NULL,&mh,NULL,wk,1);
            double fd=(Vp-Vm)/(2*eps), rel=fabs(fd-g[d])/(1e-12+fabs(fd)+fabs(g[d]));
            if (fabs(fd)>1e-7 && rel>maxr) maxr=rel;
            if (t<6) printf("  d=%d: ana=%.10e fd=%.10e rel=%.2e\n", d, g[d], fd, rel);
        }
        printf("MAX REL GRAD ERR: %.3e\n", maxr);
        free_work(wk); free(gf); free(gw); free(g); free(u); free(u2); free(gt); free(gfield); free_gen(s); return 0;
    }

    if (test_hv) {
        Work *wk=alloc_work(s);
        int n=s->n_dofs, nn=s->nn;
        double *u=(double*)malloc(n*sizeof(double)), *du=(double*)malloc(n*sizeof(double));
        double *u2=(double*)malloc(n*sizeof(double)), *gt=(double*)malloc(nn*sizeof(double)), *dgt=(double*)malloc(nn*sizeof(double));
        double *gf=(double*)malloc(nn*sizeof(double)), *gw=(double*)malloc(nn*sizeof(double));
        double *gp=(double*)malloc(n*sizeof(double)), *gm=(double*)malloc(n*sizeof(double)), *hv=(double*)malloc(n*sizeof(double));
        for (int d=0;d<n;d++) { u[d]=gfield[s->dof_node[d]]; du[d]=1e-3*sin(1.3*d+0.7); }
        cache_base(s, gfield, wk, 1);
        unpack_du(s, du, dgt);
        eval_hv(s, dgt, gf, wk, 1);
        pack_grad(s, gf, gw, hv);
        double eps=1e-6, V0, mh;
        for (int d=0;d<n;d++) u2[d]=u[d]+eps*du[d];
        unpack_u(s,u2,gt); eval_gen(s,gt,&V0,gf,&mh,NULL,wk,1); pack_grad(s,gf,gw,gp);
        for (int d=0;d<n;d++) u2[d]=u[d]-eps*du[d];
        unpack_u(s,u2,gt); eval_gen(s,gt,&V0,gf,&mh,NULL,wk,1); pack_grad(s,gf,gw,gm);
        double num=0, den=0;
        for (int d=0;d<n;d++) { double fd=(gp[d]-gm[d])/(2*eps); num+=(fd-hv[d])*(fd-hv[d]); den+=fd*fd; }
        printf("HV REL L2 ERR: %.3e (||fd||=%.3e)\n", sqrt(num/den), sqrt(den));
        /* Also symmetry test: v^T H w vs w^T H v */
        double *du2=(double*)malloc(n*sizeof(double)), *hv2=(double*)malloc(n*sizeof(double));
        for (int d=0;d<n;d++) du2[d]=1e-3*cos(2.1*d+0.3);
        unpack_du(s, du2, dgt); eval_hv(s, dgt, gf, wk, 1); pack_grad(s, gf, gw, hv2);
        double s1=dot(n, du2, hv), s2=dot(n, du, hv2);
        printf("HV SYMMETRY ERR: %.3e (s1=%.10e s2=%.10e)\n", fabs(s1-s2)/fabs(s1), s1, s2);
        free_work(wk); free(u); free(du); free(du2); free(u2); free(gt); free(dgt); free(gf); free(gw); free(gp); free(gm); free(hv); free(hv2); free(gfield); free_gen(s); return 0;
    }
    printf("HKT_GEN: L=%.4f delta=%.4f (%d,%d,%d)->(%d,%d,%d) sx=%.2f ay=%.2f sz=%.2f\n",
           P.L, P.delta, s->nx, s->ny, s->nz, s->mx, s->my, s->mz, P.sx, P.ay, P.sz);
    double volh=0, Vf=0, gf_n=0;
    if (P.newton) {
        if (P.pre_lbfgs>0) {
            Params Ppre=P; Ppre.max_iter=P.pre_lbfgs;
            solve_lbfgs(s,gfield,&Ppre,verbose);
        }
        volh=solve_newton_cg(s,gfield,&P,verbose,&Vf,&gf_n);
        printf("FINAL_NT V=%.14e |g|_2=%.3e\n", Vf, gf_n);
    } else {
        volh=solve_lbfgs(s,gfield,&P,verbose);
    }
    diagnostics(s,gfield,axis_csv,volh);
    if (save_path) save_sol(save_path,s,gfield);
    free(gfield); free_gen(s);
    return 0;
}
