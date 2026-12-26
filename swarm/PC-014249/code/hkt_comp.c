/*
 * hkt_comp.c -- EXACT Pressure-Supported Nearly-Incompressible 3D Line-Tied HKT RMHD
 * Equilibrium Solver using the Exact Compressible Potential Representation (g, phi)
 * on (x0, y, z0) coordinates!
 *
 * Map (x0, y, z) -> (x, y0, z):
 *   x(x0, y, z)  = x0 + g_y(x0, y, z) + phi(x0, y, z)
 *   y0(x0, y, z) = y  + g_x0(x0, y, z)
 *
 * Jacobian: h = 1 + g_xy > 0, K = h + phi_x > 0,  J = K / h > 0.
 * Volume element: d^3 x0 = h dx0 dy dz,  d^3 x = K dx0 dy dz.
 *
 * EXACT fixed linear Dirichlet BC on deformed conducting wall x0 = a (ZERO aliasing!):
 *   g(a, y, z) = -(delta / k) * sin(k * y) * sin(pi * z / L),  phi(a, y, z) = 0
 *   => x(a, y, z) = a - delta * cos(k * y) * sin(pi * z / L), y0 sliding freely!
 *
 * EXACT footpoint BC at z = 0: g = 0, phi = 0.
 * EXACT symmetries on quarter domain (x0 in [0,a], y in [-0.5,0.5), z in [0,L/2]):
 *   S1 (x0=0):  g even in y, phi odd in y.
 *   S2 (z=L/2): g odd in y,  phi even in y.
 *   (So at x0=0, z=L/2: g = 0 AND phi = 0!)
 *
 * EXACT Newcomb potential energy (p0(x0) = 0.1 - 0.5*x0^2, gamma = 5/3):
 *   V[g, phi] = int [ (p0/(gamma-1)) * h^gamma * K^(1-gamma)
 *                     + (num_x^2 + q^2 + h^2) / (2*K) ] dx0 dy dz
 *   where q = x0 - g_xz,  u = g_yz + phi_z,  v = g_yy + phi_y,  num_x = h*u + v*q.
 * Setting phi === 0 recovers exact incompressible J === 1 RMHD (hkt_gen.c)!
 *
 * Compile: gcc -O3 -march=native -fopenmp hkt_comp.c -lm -o hkt_comp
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
    double a, k, delta, L, p_base, gamma;
    double sx, ay, sz, over;
    int nx, ny, nz;
    int max_iter, m_lbfgs, n_threads;
    double gtol;
    int incomp; /* 1 = fix phi=0 (exact J=1 RMHD) */
} Params;

typedef struct {
    int nx, ny, nz, nxp, nyp, nzp, mx, my, mz, nn, nq, n_dofs;
    double a, k, delta, L, p_base, gamma;
    double sx, ay, sz;
    double *xv, *yv, *zv, *w_sin;
    double *Dx, *Dy, *Dz, *Dyy;
    double *xq, *yq, *zq, *wxq, *wyq, *wzq, *p0_q;
    double *Bx, *BDx, *BxT, *BDxT;
    double *By, *BDy, *BD2y, *ByT, *BDyT, *BD2yT;
    double *Bz, *BDz, *BzT, *BDzT;
    /* DOFs: interleaved [g, phi] -> nn*2 */
    int *dof_map; /* [nn*2] >=0 dof, -1 zero, -2 wall g, -3 sym slave */
    int *dof_node, *dof_comp;
    int *sym_src, *sym_dst, *sym_sgn;
    int n_sym;
    double *g_wall;
    double *dx_eff, *dy_eff, *dz_eff, *wnx, *wny, *wnz;
    double vol_exact;
} Comp;

static inline int idN(const Comp *s, int i, int j, int m) { return (i*s->nyp + j)*s->nzp + m; }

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
    for (int i=0;i<N;i++) for (int j=0;j<N;j++) {
        double d=u[i]-u[j], dv=0, d2v=0;
        for (int k=1;k<=K;k++) { double ang=2*M_PI*k*d; dv+=-4*M_PI*k*sin(ang); d2v+=-8*M_PI*M_PI*k*k*cos(ang); }
        D[i*N+j]=dv/N; D2[i*N+j]=d2v/N;
    }
}

static void build_fourier_all(int N, const double *u, int mq, const double *v,
                              double *B, double *BD, double *BD2) {
    int K=(N-1)/2;
    for (int q=0;q<mq;q++) for (int j=0;j<N;j++) {
        double d=v[q]-u[j], val=1.0, dv=0.0, d2v=0.0;
        for (int k=1;k<=K;k++) {
            double ang=2*M_PI*k*d, c=cos(ang), sn=sin(ang), wk=2*M_PI*k;
            val+=2*c; dv+=-2*wk*sn; d2v+=-2*wk*wk*c;
        }
        B[q*N+j]=val/N; BD[q*N+j]=dv/N; BD2[q*N+j]=d2v/N;
    }
}

static void mat_mul(int m, int k, int n, const double *A, const double *B, double *C) {
    for (int i=0;i<m;i++) for (int j=0;j<n;j++) { double s=0; for (int p=0;p<k;p++) s+=A[i*k+p]*B[p*n+j]; C[i*n+j]=s; }
}
static void transpose(int m, int n, const double *A, double *AT) {
    for (int i=0;i<m;i++) for (int j=0;j<n;j++) AT[j*m+i]=A[i*n+j];
}

static Comp *create_comp(const Params *P) {
    Comp *s=(Comp*)calloc(1,sizeof(Comp));
    if (P->ny%2!=1) { fprintf(stderr,"ERROR: ny must be odd!\n"); exit(1); }
    int mx=(int)ceil(P->over*P->nx);
    int my=(int)ceil(P->over*P->ny); if (my%2==0) my++;
    int mz=(int)ceil(P->over*P->nz);
    s->nx=P->nx; s->ny=P->ny; s->nz=P->nz;
    s->nxp=P->nx+1; s->nyp=P->ny; s->nzp=P->nz+1;
    s->mx=mx; s->my=my; s->mz=mz;
    s->nn=s->nxp*s->nyp*s->nzp; s->nq=mx*my*mz;
    s->a=P->a; s->k=P->k; s->delta=P->delta; s->L=P->L;
    s->p_base=P->p_base; s->gamma=P->gamma;
    s->sx=P->sx; s->ay=P->ay; s->sz=P->sz;
    s->vol_exact=P->a*1.0*0.5*P->L;

    /* X */
    double *sn=(double*)malloc(s->nxp*sizeof(double)), *bwx=(double*)malloc(s->nxp*sizeof(double));
    double *Dxu=(double*)malloc(s->nxp*s->nxp*sizeof(double)), *cwx=(double*)malloc(s->nxp*sizeof(double));
    cheb_lobatto_01(s->nx, sn, bwx, Dxu, cwx);
    double *sqx=(double*)malloc(mx*sizeof(double)), *wqx=(double*)malloc(mx*sizeof(double));
    gauss_legendre_01(mx, sqx, wqx);
    s->xv=(double*)malloc(s->nxp*sizeof(double)); s->wnx=(double*)malloc(s->nxp*sizeof(double));
    s->dx_eff=(double*)malloc(s->nxp*sizeof(double)); s->Dx=(double*)malloc(s->nxp*s->nxp*sizeof(double));
    for (int i=0;i<s->nxp;i++) {
        double t=sn[i];
        double xp=(P->sx>1e-10)?P->a*P->sx*cosh(P->sx*t)/sinh(P->sx):P->a;
        s->xv[i]=(P->sx>1e-10)?P->a*sinh(P->sx*t)/sinh(P->sx):P->a*t;
        s->wnx[i]=cwx[i]*xp;
        for (int j=0;j<s->nxp;j++) s->Dx[i*s->nxp+j]=Dxu[i*s->nxp+j]/xp;
    }
    for (int i=0;i<s->nxp;i++) {
        double dl=(i>0)?(s->xv[i]-s->xv[i-1]):(s->xv[1]-s->xv[0]);
        double dr=(i<s->nx)?(s->xv[i+1]-s->xv[i]):(s->xv[i]-s->xv[i-1]);
        s->dx_eff[i]=0.5*(dl+dr);
    }
    s->Bx=(double*)malloc(mx*s->nxp*sizeof(double)); s->BDx=(double*)malloc(mx*s->nxp*sizeof(double));
    s->BxT=(double*)malloc(s->nxp*mx*sizeof(double)); s->BDxT=(double*)malloc(s->nxp*mx*sizeof(double));
    build_cheb_interp(s->nx, sn, bwx, mx, sqx, s->Bx);
    mat_mul(mx, s->nxp, s->nxp, s->Bx, Dxu, s->BDx);
    s->xq=(double*)malloc(mx*sizeof(double)); s->wxq=(double*)malloc(mx*sizeof(double)); s->p0_q=(double*)malloc(mx*sizeof(double));
    for (int q=0;q<mx;q++) {
        double t=sqx[q];
        double xp=(P->sx>1e-10)?P->a*P->sx*cosh(P->sx*t)/sinh(P->sx):P->a;
        s->xq[q]=(P->sx>1e-10)?P->a*sinh(P->sx*t)/sinh(P->sx):P->a*t;
        s->wxq[q]=wqx[q]*xp; s->p0_q[q]=P->p_base-0.5*s->xq[q]*s->xq[q];
        for (int j=0;j<s->nxp;j++) s->BDx[q*s->nxp+j]/=xp;
    }
    transpose(mx,s->nxp,s->Bx,s->BxT); transpose(mx,s->nxp,s->BDx,s->BDxT);
    free(sn); free(bwx); free(Dxu); free(cwx); free(sqx); free(wqx);

    /* Y */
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
            s->Dyy[j*s->nyp+j2]=D2yu[j*s->nyp+j2]/(yp*yp)-(ypp/(yp*yp*yp))*Dyu[j*s->nyp+j2];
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
        s->yq[q]=u-(P->ay/(2*M_PI))*sin(2*M_PI*u); s->wyq[q]=yp/my;
        for (int j=0;j<s->nyp;j++) {
            double d1=s->BDy[q*s->nyp+j], d2=s->BD2y[q*s->nyp+j];
            s->BDy[q*s->nyp+j]=d1/yp; s->BD2y[q*s->nyp+j]=d2/(yp*yp)-(ypp/(yp*yp*yp))*d1;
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

    /* DOF map for (g, phi):
     * g:   z=0 -> 0;  x0=a -> -(delta/k)*sin(k*y)*sin(pi*z/L);  x0=0 -> even in y;  z=L/2 -> odd in y.
     * phi: z=0 -> 0;  x0=a -> 0;                               x0=0 -> odd in y;   z=L/2 -> even in y.
     */
    s->dof_map=(int*)malloc(s->nn*2*sizeof(int));
    s->g_wall=(double*)calloc(s->nn,sizeof(double));
    s->sym_src=(int*)malloc(s->nn*2*sizeof(int));
    s->sym_dst=(int*)malloc(s->nn*2*sizeof(int));
    s->sym_sgn=(int*)malloc(s->nn*2*sizeof(int));
    s->n_sym=0;
    int nd=0, nhy=s->ny/2;
    for (int i=0;i<=s->nx;i++)
      for (int j=0;j<s->ny;j++) {
        int jo=(s->ny-j)%s->ny;
        for (int m=0;m<=s->nz;m++) {
            int id=idN(s,i,j,m);
            /* g (comp 0) */
            if (m==0) s->dof_map[id*2]=-1;
            else if (i==s->nx) { s->dof_map[id*2]=-2; s->g_wall[id]=-(P->delta/P->k)*sin(P->k*s->yv[j])*s->w_sin[m]; }
            else if (i==0 && m==s->nz) s->dof_map[id*2]=-1;
            else if (i==0) {
                if (j<=nhy) s->dof_map[id*2]=nd++;
                else { s->dof_map[id*2]=-3; s->sym_src[s->n_sym]=idN(s,i,jo,m)*2; s->sym_dst[s->n_sym]=id*2; s->sym_sgn[s->n_sym]=+1; s->n_sym++; }
            } else if (m==s->nz) {
                if (j==0) s->dof_map[id*2]=-1;
                else if (j<=nhy) s->dof_map[id*2]=nd++;
                else { s->dof_map[id*2]=-3; s->sym_src[s->n_sym]=idN(s,i,jo,m)*2; s->sym_dst[s->n_sym]=id*2; s->sym_sgn[s->n_sym]=-1; s->n_sym++; }
            } else s->dof_map[id*2]=nd++;

            /* phi (comp 1) */
            if (P->incomp || m==0 || i==s->nx || (i==0 && m==s->nz)) s->dof_map[id*2+1]=-1;
            else if (i==0) {
                if (j==0) s->dof_map[id*2+1]=-1;
                else if (j<=nhy) s->dof_map[id*2+1]=nd++;
                else { s->dof_map[id*2+1]=-3; s->sym_src[s->n_sym]=idN(s,i,jo,m)*2+1; s->sym_dst[s->n_sym]=id*2+1; s->sym_sgn[s->n_sym]=-1; s->n_sym++; }
            } else if (m==s->nz) {
                if (j<=nhy) s->dof_map[id*2+1]=nd++;
                else { s->dof_map[id*2+1]=-3; s->sym_src[s->n_sym]=idN(s,i,jo,m)*2+1; s->sym_dst[s->n_sym]=id*2+1; s->sym_sgn[s->n_sym]=+1; s->n_sym++; }
            } else s->dof_map[id*2+1]=nd++;
        }
      }
    s->n_dofs=nd;
    s->dof_node=(int*)malloc(nd*sizeof(int)); s->dof_comp=(int*)malloc(nd*sizeof(int));
    for (int id=0;id<s->nn;id++) for (int c=0;c<2;c++) { int d=s->dof_map[id*2+c]; if (d>=0){s->dof_node[d]=id;s->dof_comp[d]=c;} }
    return s;
}

static void free_comp(Comp *s) {
    free(s->xv); free(s->yv); free(s->zv); free(s->w_sin);
    free(s->Dx); free(s->Dy); free(s->Dz); free(s->Dyy);
    free(s->xq); free(s->yq); free(s->zq); free(s->wxq); free(s->wyq); free(s->wzq); free(s->p0_q);
    free(s->Bx); free(s->BDx); free(s->BxT); free(s->BDxT);
    free(s->By); free(s->BDy); free(s->BD2y); free(s->ByT); free(s->BDyT); free(s->BD2yT);
    free(s->Bz); free(s->BDz); free(s->BzT); free(s->BDzT);
    free(s->dof_map); free(s->dof_node); free(s->dof_comp);
    free(s->sym_src); free(s->sym_dst); free(s->sym_sgn);
    free(s->g_wall); free(s->dx_eff); free(s->dy_eff); free(s->dz_eff);
    free(s->wnx); free(s->wny); free(s->wnz); free(s);
}

typedef struct {
    double *A0,*A1,*P0,*P1;
    double *B_y,*B_yy,*B_yz,*B_z,*B_py,*B_pz,*B_p;
    double *gxy,*gxz,*gyy,*gyz,*phx,*phy,*phz;
    double *PwK,*Pwh,*Pwq,*Pwu,*Pwv;
    double *T2,*T1;
} Work;

static Work *alloc_work(const Comp *s) {
    Work *w=(Work*)malloc(sizeof(Work));
    size_t sA=(size_t)s->nxp*s->nyp*s->mz, sB=(size_t)s->nxp*s->my*s->mz, sQ=(size_t)s->mx*s->my*s->mz;
    w->A0=(double*)malloc(sA*sizeof(double)); w->A1=(double*)malloc(sA*sizeof(double));
    w->P0=(double*)malloc(sA*sizeof(double)); w->P1=(double*)malloc(sA*sizeof(double));
    w->B_y=(double*)malloc(sB*sizeof(double)); w->B_yy=(double*)malloc(sB*sizeof(double));
    w->B_yz=(double*)malloc(sB*sizeof(double)); w->B_z=(double*)malloc(sB*sizeof(double));
    w->B_py=(double*)malloc(sB*sizeof(double)); w->B_pz=(double*)malloc(sB*sizeof(double)); w->B_p=(double*)malloc(sB*sizeof(double));
    w->gxy=(double*)malloc(sQ*sizeof(double)); w->gxz=(double*)malloc(sQ*sizeof(double));
    w->gyy=(double*)malloc(sQ*sizeof(double)); w->gyz=(double*)malloc(sQ*sizeof(double));
    w->phx=(double*)malloc(sQ*sizeof(double)); w->phy=(double*)malloc(sQ*sizeof(double)); w->phz=(double*)malloc(sQ*sizeof(double));
    w->PwK=(double*)malloc(sQ*sizeof(double)); w->Pwh=(double*)malloc(sQ*sizeof(double));
    w->Pwq=(double*)malloc(sQ*sizeof(double)); w->Pwu=(double*)malloc(sQ*sizeof(double)); w->Pwv=(double*)malloc(sQ*sizeof(double));
    w->T2=(double*)malloc(sB*sizeof(double)); w->T1=(double*)malloc(sA*sizeof(double));
    return w;
}
static void free_work(Work *w) {
    free(w->A0); free(w->A1); free(w->P0); free(w->P1);
    free(w->B_y); free(w->B_yy); free(w->B_yz); free(w->B_z);
    free(w->B_py); free(w->B_pz); free(w->B_p);
    free(w->gxy); free(w->gxz); free(w->gyy); free(w->gyz);
    free(w->phx); free(w->phy); free(w->phz);
    free(w->PwK); free(w->Pwh); free(w->Pwq); free(w->Pwu); free(w->Pwv);
    free(w->T2); free(w->T1); free(w);
}

static void ap_z2(int nx,int ny,int nz,int mz,const double *M,const double *in2,int c,double *out,int nt){
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<nx;i++) for (int j=0;j<ny;j++) {
        const double *iv=in2+((size_t)(i*ny+j)*nz)*2+c; double *o=out+(size_t)(i*ny+j)*mz;
        for (int q=0;q<mz;q++) { const double *r=M+q*nz; double sm=0; for (int m=0;m<nz;m++) sm+=r[m]*iv[m*2]; o[q]=sm; }
    }
}
static void ap_zT2(int nx,int ny,int nz,int mz,const double *MT,const double *in,double *out2,int c,int add,int nt){
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<nx;i++) for (int j=0;j<ny;j++) {
        const double *iv=in+(size_t)(i*ny+j)*mz; double *o=out2+((size_t)(i*ny+j)*nz)*2+c;
        for (int m=0;m<nz;m++) { const double *r=MT+m*mz; double sm=0; for (int q=0;q<mz;q++) sm+=r[q]*iv[q]; o[m*2]=add?(o[m*2]+sm):sm; }
    }
}
static void ap_z1(int nx,int ny,int nz,int mz,const double *M,const double *in,double *out,int nt){
    #pragma omp parallel for num_threads(nt) collapse(2)
    for (int i=0;i<nx;i++) for (int j=0;j<ny;j++) {
        const double *iv=in+(size_t)(i*ny+j)*nz; double *o=out+(size_t)(i*ny+j)*mz;
        for (int q=0;q<mz;q++) { const double *r=M+q*nz; double sm=0; for (int m=0;m<nz;m++) sm+=r[m]*iv[m]; o[q]=sm; }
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

static int eval_comp(const Comp *s, const double *gp, double *V_out, double *grad,
                     double *minh_out, double *minJ_out, double *maxJd_out,
                     double *volK_out, double *volh_out, Work *w, int nt) {
    int nxp=s->nxp, nyp=s->nyp, nzp=s->nzp, mx=s->mx, my=s->my, mz=s->mz;
    double gam=s->gamma, gm1=gam-1.0, inv_gm1=1.0/gm1, g_ogm1=gam/gm1;

    ap_z2(nxp,nyp,nzp,mz,s->Bz, gp,0,w->A0,nt);
    ap_z2(nxp,nyp,nzp,mz,s->BDz,gp,0,w->A1,nt);
    ap_z2(nxp,nyp,nzp,mz,s->Bz, gp,1,w->P0,nt);
    ap_z2(nxp,nyp,nzp,mz,s->BDz,gp,1,w->P1,nt);

    ap_y(nxp,nyp,my,mz,s->BDy, w->A0,w->B_y, nt);
    ap_y(nxp,nyp,my,mz,s->BD2y,w->A0,w->B_yy,nt);
    ap_y(nxp,nyp,my,mz,s->BDy, w->A1,w->B_yz,nt);
    ap_y(nxp,nyp,my,mz,s->By,  w->A1,w->B_z, nt);
    ap_y(nxp,nyp,my,mz,s->By,  w->P0,w->B_p, nt);
    ap_y(nxp,nyp,my,mz,s->BDy, w->P0,w->B_py,nt);
    ap_y(nxp,nyp,my,mz,s->By,  w->P1,w->B_pz,nt);

    ap_x(nxp,mx,my,mz,s->BDx,w->B_y, w->gxy,nt);
    ap_x(nxp,mx,my,mz,s->BDx,w->B_z, w->gxz,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_yy,w->gyy,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_yz,w->gyz,nt);
    ap_x(nxp,mx,my,mz,s->BDx,w->B_p, w->phx,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_py,w->phy,nt);
    ap_x(nxp,mx,my,mz,s->Bx, w->B_pz,w->phz,nt);

    double Vt=0, minh=1e300, minJ=1e300, maxJd=0, volK=0, volh=0;
    int bad=0;
    #pragma omp parallel for num_threads(nt) collapse(2) reduction(+:Vt,volK,volh) reduction(min:minh,minJ) reduction(max:maxJd) reduction(|:bad)
    for (int i=0;i<mx;i++) for (int j=0;j<my;j++) {
        double wxy=s->wxq[i]*s->wyq[j], x0=s->xq[i], p0=s->p0_q[i];
        size_t base=(size_t)(i*my+j)*mz;
        for (int m=0;m<mz;m++) {
            size_t k=base+m;
            double h=1.0+w->gxy[k], K=h+w->phx[k];
            double vol=wxy*s->wzq[m];
            volK+=vol*K; volh+=vol*h;
            if (h<=0.0 || K<=0.0) { bad=1; if (h<minh) minh=h; if (K/fmax(h,1e-12)<minJ) minJ=K/fmax(h,1e-12); continue; }
            double J=K/h;
            if (h<minh) minh=h;
            if (J<minJ) minJ=J;
            double jd=fabs(J-1.0); if (jd>maxJd) maxJd=jd;

            double q=x0-w->gxz[k], u=w->gyz[k]+w->phz[k], v=w->gyy[k]+w->phy[k];
            double nxv=h*u+v*q;
            double S=nxv*nxv+q*q+h*h;
            double invK=1.0/K;
            double Jmg=pow(J, -gm1); /* (h/K)^(gamma-1) */
            double W = p0*inv_gm1*h*Jmg + 0.5*S*invK;
            Vt += vol*W;
            if (grad) {
                double pJ = p0*Jmg/J; /* p0*(h/K)^gamma */
                double Peff = pJ + 0.5*S*invK*invK;
                w->PwK[k] = vol * (-Peff);
                w->Pwh[k] = vol * (g_ogm1*p0*Jmg + (nxv*u + h)*invK);
                w->Pwq[k] = vol * (-(nxv*v + q)*invK); /* already negated for g_xz = -dq */
                w->Pwu[k] = vol * ((nxv*h)*invK);
                w->Pwv[k] = vol * ((nxv*q)*invK);
            }
        }
    }
    if (grad && !bad) {
        /* gxy gets Pwh + PwK; put into w->Pwh (reuse!) */
        for (size_t k=0;k<(size_t)s->nq;k++) w->Pwh[k] += w->PwK[k];
        /* g (comp 0): gxy=BDx BDy Bz, gyy=Bx BD2y Bz, gxz=BDx By BDz, gyz=Bx BDy BDz */
        ap_xT(nxp,mx,my,mz,s->BDxT,w->Pwh,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->BDyT,w->T2,w->T1,0,nt);
        ap_xT(nxp,mx,my,mz,s->BxT, w->Pwv,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->BD2yT,w->T2,w->T1,1,nt);
        ap_zT2(nxp,nyp,nzp,mz,s->BzT,w->T1,grad,0,0,nt);

        ap_xT(nxp,mx,my,mz,s->BDxT,w->Pwq,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->ByT, w->T2,w->T1,0,nt);
        ap_xT(nxp,mx,my,mz,s->BxT, w->Pwu,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->BDyT,w->T2,w->T1,1,nt);
        ap_zT2(nxp,nyp,nzp,mz,s->BDzT,w->T1,grad,0,1,nt);

        /* phi (comp 1): phx=BDx By Bz, phy=Bx BDy Bz, phz=Bx By BDz */
        ap_xT(nxp,mx,my,mz,s->BDxT,w->PwK,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->ByT, w->T2,w->T1,0,nt);
        ap_xT(nxp,mx,my,mz,s->BxT, w->Pwv,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->BDyT,w->T2,w->T1,1,nt);
        ap_zT2(nxp,nyp,nzp,mz,s->BzT,w->T1,grad,1,0,nt);

        ap_xT(nxp,mx,my,mz,s->BxT, w->Pwu,w->T2,0,nt);
        ap_yT(nxp,nyp,my,mz,s->ByT, w->T2,w->T1,0,nt);
        ap_zT2(nxp,nyp,nzp,mz,s->BDzT,w->T1,grad,1,1,nt);
    }
    *V_out=Vt; *minh_out=minh; *minJ_out=minJ; *maxJd_out=maxJd;
    if (volK_out) *volK_out=volK;
    if (volh_out) *volh_out=volh;
    return bad?0:1;
}

static void unpack_u(const Comp *s, const double *u, double *gp) {
    for (int id=0;id<s->nn;id++) {
        int d0=s->dof_map[id*2], d1=s->dof_map[id*2+1];
        if (d0>=0) gp[id*2]=u[d0]; else if (d0==-1) gp[id*2]=0.0; else if (d0==-2) gp[id*2]=s->g_wall[id];
        if (d1>=0) gp[id*2+1]=u[d1]; else if (d1==-1) gp[id*2+1]=0.0;
    }
    for (int k=0;k<s->n_sym;k++) gp[s->sym_dst[k]]=s->sym_sgn[k]*gp[s->sym_src[k]];
}
static void pack_grad(const Comp *s, const double *gin, double *gw, double *gu) {
    memcpy(gw, gin, (size_t)s->nn*2*sizeof(double));
    for (int k=s->n_sym-1;k>=0;k--) { gw[s->sym_src[k]]+=s->sym_sgn[k]*gw[s->sym_dst[k]]; gw[s->sym_dst[k]]=0.0; }
    for (int d=0;d<s->n_dofs;d++) gu[d]=gw[s->dof_node[d]*2+s->dof_comp[d]];
}

static void diagnostics(const Comp *s, const double *gp, const char *axis_csv, double volK, double volh) {
    int nxp=s->nxp, nyp=s->nyp, nzp=s->nzp, nn=s->nn;
    double *gx=(double*)malloc(nn*sizeof(double)), *h=(double*)malloc(nn*sizeof(double)), *K=(double*)malloc(nn*sizeof(double));
    double *Bx=(double*)malloc(nn*sizeof(double)), *By=(double*)malloc(nn*sizeof(double)), *jz=(double*)malloc(nn*sizeof(double));
    double *v_arr=(double*)malloc(nn*sizeof(double));

    for (int i=0;i<nxp;i++) for (int j=0;j<nyp;j++) for (int m=0;m<nzp;m++) {
        double v=0; for (int i2=0;i2<nxp;i2++) v+=s->Dx[i*nxp+i2]*gp[idN(s,i2,j,m)*2];
        gx[idN(s,i,j,m)]=v;
    }
    for (int i=0;i<nxp;i++) for (int j=0;j<nyp;j++) for (int m=0;m<nzp;m++) {
        int id=idN(s,i,j,m);
        double gxy=0,gxz=0,gyy=0,gyz=0,phx=0,phy=0,phz=0;
        for (int j2=0;j2<nyp;j2++) {
            int k=idN(s,i,j2,m);
            gxy+=s->Dy[j*nyp+j2]*gx[k];
            gyy+=s->Dyy[j*nyp+j2]*gp[k*2];
            phy+=s->Dy[j*nyp+j2]*gp[k*2+1];
            double gz=0; for (int m2=0;m2<nzp;m2++) gz+=s->Dz[m*nzp+m2]*gp[idN(s,i,j2,m2)*2];
            gyz+=s->Dy[j*nyp+j2]*gz;
        }
        for (int m2=0;m2<nzp;m2++) {
            int k=idN(s,i,j,m2);
            gxz+=s->Dz[m*nzp+m2]*gx[k];
            phz+=s->Dz[m*nzp+m2]*gp[k*2+1];
        }
        for (int i2=0;i2<nxp;i2++) phx+=s->Dx[i*nxp+i2]*gp[idN(s,i2,j,m)*2+1];
        h[id]=1.0+gxy; K[id]=h[id]+phx;
        double q=s->xv[i]-gxz, u=gyz+phz, vv=gyy+phy;
        v_arr[id]=vv;
        By[id]=q/K[id];
        Bx[id]=(h[id]*u + vv*q)/K[id];
    }

    double jsum=0,jsum2=0,jJsum=0,jJsum2=0,jmax=0,minhn=1e300,minJn=1e300,maxJdn=0;
    double *jz_ax=(double*)malloc(nzp*sizeof(double)), *J_ax=(double*)malloc(nzp*sizeof(double)), *h_ax=(double*)malloc(nzp*sizeof(double)), *K_ax=(double*)malloc(nzp*sizeof(double));
    for (int i=0;i<nxp;i++) for (int j=0;j<nyp;j++) for (int m=0;m<nzp;m++) {
        int id=idN(s,i,j,m);
        double J=K[id]/h[id];
        if (h[id]<minhn) minhn=h[id];
        if (J<minJn) minJn=J;
        if (fabs(J-1)>maxJdn) maxJdn=fabs(J-1);
        double bx_x=0,by_x=0,bx_y=0,by_y=0;
        for (int i2=0;i2<nxp;i2++) { double d=s->Dx[i*nxp+i2]; int k=idN(s,i2,j,m); bx_x+=d*Bx[k]; by_x+=d*By[k]; }
        for (int j2=0;j2<nyp;j2++) { double d=s->Dy[j*nyp+j2]; int k=idN(s,i,j2,m); bx_y+=d*Bx[k]; by_y+=d*By[k]; }
        /* dx = (1/K) d_x0, dy|_x = d_y - (v/K) d_x0! */
        double invK=1.0/K[id];
        jz[id]=invK*by_x - (bx_y - (v_arr[id]*invK)*bx_x);
        if (fabs(jz[id])>jmax) jmax=fabs(jz[id]);
    }
    for (int m=0;m<nzp;m++) {
        int id=idN(s,0,0,m);
        jz_ax[m]=jz[id]; J_ax[m]=K[id]/h[id]; h_ax[m]=h[id]; K_ax[m]=K[id];
        jsum+=jz[id]; jsum2+=jz[id]*jz[id];
        jJsum+=jz[id]*J_ax[m]; jJsum2+=(jz[id]*J_ax[m])*(jz[id]*J_ax[m]);
    }
    double jm=jsum/nzp, js=sqrt(fmax(0.0,jsum2/nzp-jm*jm));
    double jJm=jJsum/nzp, jJs=sqrt(fmax(0.0,jJsum2/nzp-jJm*jJm));

    /* Check B.grad(jz) - j.grad(Bz) along axis (Bz = 1/J, so jz*J == const along axis!) */
    double xt=0,yt=0,zt=0;
    for (int km=s->nx-1;km<=s->nx;km++) {
        double ck=0; for (int i=0;i<=s->nx;i++) ck+=((i==0||i==s->nx)?0.5:1.0)*gp[idN(s,i,1,s->nz)*2]*cos(M_PI*km*i/s->nx);
        ck*=(km==s->nx?1.0:2.0)/s->nx; xt=fmax(xt,fabs(ck));
    }
    for (int km=(s->ny-1)/2-1;km<=(s->ny-1)/2;km++) {
        double sk=0; for (int j=0;j<s->ny;j++) sk+=gp[idN(s,s->nx/2,j,s->nz)*2]*sin(2*M_PI*km*j/s->ny);
        yt=fmax(yt,fabs(sk*2.0/s->ny));
    }
    for (int km=s->nz-1;km<=s->nz;km++) {
        double ck=0; for (int m=0;m<=s->nz;m++) ck+=((m==0||m==s->nz)?0.5:1.0)*h_ax[m]*cos(M_PI*km*m/s->nz);
        ck*=(km==s->nz?1.0:2.0)/s->nz; zt=fmax(zt,fabs(ck));
    }

    if (axis_csv) {
        FILE *f=fopen(axis_csv,"w");
        if (f) {
            fprintf(f,"z,h_axis,K_axis,J_axis,dx_dx0,dy_dy0,jz_axis,jz_times_J\n");
            for (int m=0;m<nzp;m++) fprintf(f,"%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                s->zv[m],h_ax[m],K_ax[m],J_ax[m],K_ax[m],1.0/h_ax[m],jz_ax[m],jz_ax[m]*J_ax[m]);
            fclose(f);
        }
    }

    printf("SUMMARY L=%.4f d=%.4f (%d,%d,%d)->(%d,%d,%d) sx=%.2f ay=%.2f sz=%.2f | "
           "volErr=(%.1e,%.1e) h_m=%.6f K_m=%.6f min_h=%.6f J=[%.5f,%.5f] max|J-1|=%.5f | "
           "j_ax=%.6f+-%.2e jJ=%.6f+-%.2e (z0=%.6f zm=%.6f) max_jz=%.5f | tail=(%.1e,%.1e,%.1e)\n",
           s->L, s->delta, s->nx, s->ny, s->nz, s->mx, s->my, s->mz, s->sx, s->ay, s->sz,
           fabs(volK-s->vol_exact)/s->vol_exact, fabs(volh-s->vol_exact)/s->vol_exact,
           h_ax[s->nz], K_ax[s->nz], minhn, minJn, 1.0+maxJdn, maxJdn,
           jm, js, jJm, jJs, jz_ax[0], jz_ax[s->nz], jmax, xt, yt, zt);

    free(gx); free(h); free(K); free(Bx); free(By); free(jz); free(v_arr);
    free(jz_ax); free(J_ax); free(h_ax); free(K_ax);
}

static void save_sol(const char *path, const Comp *s, const double *gp) {
    FILE *f=fopen(path,"wb"); if (!f) { perror(path); return; }
    int hdr[4]={s->nx,s->ny,s->nz,3};
    double dhr[7]={s->a,s->k,s->delta,s->L,s->sx,s->ay,s->sz};
    fwrite(hdr,sizeof(int),4,f); fwrite(dhr,sizeof(double),7,f);
    fwrite(s->xv,sizeof(double),s->nxp,f); fwrite(s->yv,sizeof(double),s->nyp,f); fwrite(s->zv,sizeof(double),s->nzp,f);
    fwrite(gp,sizeof(double),(size_t)s->nn*2,f); fclose(f);
}

/* Exact spectral prolongation from either hdr[3]==2 (gen g-only) or hdr[3]==3 (comp g,phi)! */
static int load_interp(const char *path, const Comp *s, double *gp_out) {
    FILE *f=fopen(path,"rb"); if (!f) return 0;
    int hdr[4]; double dhr[7];
    if (fread(hdr,sizeof(int),4,f)!=4 || fread(dhr,sizeof(double),7,f)!=7) { fclose(f); return 0; }
    int ox=hdr[0], oy=hdr[1], oz=hdr[2], typ=hdr[3];
    double osx=dhr[4], oay=dhr[5], osz=dhr[6];
    int oxp=ox+1, oyp=oy, ozp=oz+1, on=oxp*oyp*ozp;
    double *oxv=(double*)malloc(oxp*sizeof(double)), *oyv=(double*)malloc(oyp*sizeof(double)), *ozv=(double*)malloc(ozp*sizeof(double));
    int ncomp = (typ==3)?2:1;
    double *og=(double*)malloc((size_t)on*ncomp*sizeof(double));
    if (fread(oxv,sizeof(double),oxp,f)!=(size_t)oxp || fread(oyv,sizeof(double),oyp,f)!=(size_t)oyp ||
        fread(ozv,sizeof(double),ozp,f)!=(size_t)ozp || fread(og,sizeof(double),(size_t)on*ncomp,f)!=(size_t)on*ncomp) {
        fclose(f); free(oxv); free(oyv); free(ozv); free(og); return 0;
    }
    fclose(f);
    double *os=(double*)malloc(oxp*sizeof(double)), *obwx=(double*)malloc(oxp*sizeof(double)), *otx=(double*)malloc(s->nxp*sizeof(double));
    for (int i=0;i<=ox;i++) { os[i]=0.5*(1-cos(M_PI*i/ox)); obwx[i]=((i&1)?-1.0:1.0)*((i==0||i==ox)?0.5:1.0); }
    for (int i=0;i<s->nxp;i++) { double r=s->xv[i]/s->a; otx[i]=(osx>1e-10)?(asinh(r*sinh(osx))/osx):r; }
    double *Px=(double*)malloc(s->nxp*oxp*sizeof(double)); build_cheb_interp(ox,os,obwx,s->nxp,otx,Px);
    double *ou=(double*)malloc(oyp*sizeof(double)), *ntu=(double*)malloc(s->nyp*sizeof(double));
    for (int j=0;j<oyp;j++) ou[j]=(double)j/oyp;
    for (int j=0;j<s->nyp;j++) {
        double y=s->yv[j], u=y;
        for (int it=0;it<20;it++) u-=(u-(oay/(2*M_PI))*sin(2*M_PI*u)-y)/(1.0-oay*cos(2*M_PI*u));
        if (u<0) u+=1.0; if (u>=1.0) u-=1.0; ntu[j]=u;
    }
    double *Py=(double*)malloc(s->nyp*oyp*sizeof(double)), *d1=(double*)malloc(s->nyp*oyp*sizeof(double)), *d2=(double*)malloc(s->nyp*oyp*sizeof(double));
    build_fourier_all(oyp,ou,s->nyp,ntu,Py,d1,d2); free(d1); free(d2);
    double *ot=(double*)malloc(ozp*sizeof(double)), *obwz=(double*)malloc(ozp*sizeof(double)), *ntz=(double*)malloc(s->nzp*sizeof(double));
    for (int m=0;m<=oz;m++) { ot[m]=0.5*(1-cos(M_PI*m/oz)); obwz[m]=((m&1)?-1.0:1.0)*((m==0||m==oz)?0.5:1.0); }
    for (int m=0;m<s->nzp;m++) { double r=s->zv[m]/(0.5*s->L); ntz[m]=(osz>1e-10)?(asinh(r*sinh(osz))/osz):r; }
    double *Pz=(double*)malloc(s->nzp*ozp*sizeof(double)); build_cheb_interp(oz,ot,obwz,s->nzp,ntz,Pz);

    double *t1=(double*)malloc((size_t)oxp*oyp*s->nzp*sizeof(double));
    double *t2=(double*)malloc((size_t)oxp*s->nyp*s->nzp*sizeof(double));
    double *t3=(double*)malloc((size_t)s->nn*sizeof(double));
    for (int c=0;c<2;c++) {
        if (c==1 && ncomp==1) { for (int id=0;id<s->nn;id++) gp_out[id*2+1]=0.0; break; }
        if (ncomp==2) ap_z2(oxp,oyp,ozp,s->nzp,Pz,og,c,t1,1);
        else ap_z1(oxp,oyp,ozp,s->nzp,Pz,og,t1,1);
        ap_y(oxp,oyp,s->nyp,s->nzp,Py,t1,t2,1);
        ap_x(oxp,s->nxp,s->nyp,s->nzp,Px,t2,t3,1);
        for (int id=0;id<s->nn;id++) gp_out[id*2+c]=t3[id];
    }
    free(oxv); free(oyv); free(ozv); free(og); free(os); free(obwx); free(otx); free(Px);
    free(ou); free(ntu); free(Py); free(ot); free(obwz); free(ntz); free(Pz);
    free(t1); free(t2); free(t3);
    return 1;
}

static void init_guess(const Comp *s, double *gp) {
    for (int i=0;i<s->nxp;i++) for (int j=0;j<s->nyp;j++) for (int m=0;m<s->nzp;m++) {
        int id=idN(s,i,j,m);
        gp[id*2]=-(s->delta/s->k)*(sinh(s->k*s->xv[i])/sinh(s->k*s->a))*sin(s->k*s->yv[j])*s->w_sin[m];
        gp[id*2+1]=0.0;
    }
}

static double dot(int n, const double *a, const double *b) { double r=0; for (int i=0;i<n;i++) r+=a[i]*b[i]; return r; }

static void solve_lbfgs(Comp *s, double *gp, const Params *P, int verbose, double *vK_out, double *vh_out) {
    int n=s->n_dofs, nn2=s->nn*2, M=P->m_lbfgs, nt=P->n_threads;
    Work *wk=alloc_work(s);
    double *u=(double*)malloc(n*sizeof(double)), *un=(double*)malloc(n*sizeof(double));
    double *g=(double*)malloc(n*sizeof(double)), *gn=(double*)malloc(n*sizeof(double));
    double *dir=(double*)malloc(n*sizeof(double)), *q=(double*)malloc(n*sizeof(double));
    double *sq=(double*)malloc(n*sizeof(double));
    double *gf=(double*)malloc((size_t)nn2*sizeof(double)), *gw=(double*)malloc((size_t)nn2*sizeof(double)), *gt=(double*)malloc((size_t)nn2*sizeof(double));
    double **S=(double**)malloc(M*sizeof(double*)), **Y=(double**)malloc(M*sizeof(double*));
    double *rho=(double*)calloc(M,sizeof(double)), *al=(double*)calloc(M,sizeof(double));
    for (int i=0;i<M;i++) { S[i]=(double*)calloc(n,sizeof(double)); Y[i]=(double*)calloc(n,sizeof(double)); }

    for (int d=0;d<n;d++) {
        int id=s->dof_node[d], c=s->dof_comp[d], m=id%s->nzp, j=(id/s->nzp)%s->nyp, i=id/(s->nyp*s->nzp);
        double vol=s->wnx[i]*s->wny[j]*s->wnz[m];
        double dx=s->dx_eff[i], dy=s->dy_eff[j], dz=s->dz_eff[m], x0=s->xv[i];
        double hd = (c==0) ? vol*(1.0/(dy*dy*dz*dz) + 1.0/(dx*dx*dz*dz) + (x0*x0+0.1)/(dy*dy*dy*dy) + (x0*x0+0.1)/(dx*dx*dy*dy))
                           : vol*(1.2/(dx*dx) + (x0*x0)/(dy*dy) + 1.0/(dz*dz));
        sq[d] = 1.0 / sqrt(fmax(hd, 1e-18));
    }

    for (int d=0;d<n;d++) u[d]=gp[s->dof_node[d]*2+s->dof_comp[d]];
    unpack_u(s,u,gp);
    double V=0, mh=0, mJ=0, mJd=0, vK=0, vh=0;
    if (!eval_comp(s,gp,&V,gf,&mh,&mJ,&mJd,&vK,&vh,wk,nt)) {
        fprintf(stderr,"ERROR: init mh=%.6g mJ=%.6g\n",mh,mJ); exit(2);
    }
    pack_grad(s,gf,gw,g);
    if (verbose) { printf("  [init] ndofs=%d nn=%d nq=%d V=%.12e |g|_2=%.3e mh=%.5f max|J-1|=%.5f\n", n,s->nn,s->nq,V,sqrt(dot(n,g,g)),mh,mJd); fflush(stdout); }

    int head=0, hist=0; double t0=omp_get_wtime();
    for (int it=1;it<=P->max_iter;it++) {
        double gnorm=sqrt(dot(n,g,g));
        if (gnorm<=P->gtol) {
            if (verbose) printf("  [conv it=%d %.1fs] V=%.12e |g|_2=%.3e mh=%.5f max|J-1|=%.5f\n", it-1,omp_get_wtime()-t0,V,gnorm,mh,mJd);
            break;
        }
        for (int d=0;d<n;d++) q[d]=sq[d]*g[d];
        for (int k=0;k<hist;k++) { int idx=(head-1-k+M)%M; al[idx]=rho[idx]*dot(n,S[idx],q); double ak=al[idx]; for (int d=0;d<n;d++) q[d]-=ak*Y[idx][d]; }
        double gk=1.0; if (hist>0) { int l=(head-1+M)%M; double yy=dot(n,Y[l],Y[l]), sy=dot(n,S[l],Y[l]); if (yy>1e-30 && sy>0) gk=sy/yy; }
        for (int d=0;d<n;d++) dir[d]=gk*q[d];
        for (int k=hist-1;k>=0;k--) { int idx=(head-1-k+M)%M; double be=rho[idx]*dot(n,Y[idx],dir), df=al[idx]-be; for (int d=0;d<n;d++) dir[d]+=S[idx][d]*df; }
        double gTd=0; for (int d=0;d<n;d++) { dir[d]=-sq[d]*dir[d]; gTd+=g[d]*dir[d]; }
        if (gTd>=0 || !isfinite(gTd)) { hist=0; head=0; gTd=0; for (int d=0;d<n;d++) { dir[d]=-sq[d]*sq[d]*g[d]; gTd+=g[d]*dir[d]; } }
        double step=1.0, Vt=0, mht=0, mJt=0, mJdt=0, vKt=0, vht=0; int ok=0;
        for (int ls=0;ls<60;ls++) {
            for (int d=0;d<n;d++) un[d]=u[d]+step*dir[d];
            unpack_u(s,un,gt);
            if (eval_comp(s,gt,&Vt,NULL,&mht,&mJt,&mJdt,&vKt,&vht,wk,nt) && isfinite(Vt) && Vt<=V+1e-4*step*gTd) { ok=1; break; }
            step*=0.5;
        }
        if (!ok && hist>0) {
            hist=0; head=0; gTd=0; for (int d=0;d<n;d++) { dir[d]=-sq[d]*sq[d]*g[d]; gTd+=g[d]*dir[d]; }
            step=1.0;
            for (int ls=0;ls<60;ls++) {
                for (int d=0;d<n;d++) un[d]=u[d]+step*dir[d];
                unpack_u(s,un,gt);
                if (eval_comp(s,gt,&Vt,NULL,&mht,&mJt,&mJdt,&vKt,&vht,wk,nt) && isfinite(Vt) && Vt<=V+1e-4*step*gTd) { ok=1; break; }
                step*=0.5;
            }
        }
        if (!ok || step<1e-12) {
            if (verbose) printf("  [stop ls it=%d %.1fs] V=%.12e |g|_2=%.3e mh=%.5f max|J-1|=%.5f\n", it,omp_get_wtime()-t0,V,gnorm,mh,mJd);
            break;
        }
        memcpy(gp,gt,(size_t)nn2*sizeof(double));
        eval_comp(s,gp,&V,gf,&mh,&mJ,&mJd,&vK,&vh,wk,nt);
        pack_grad(s,gf,gw,gn);
        double sy=0;
        for (int d=0;d<n;d++) { double sd=(un[d]-u[d])/sq[d], yd=sq[d]*(gn[d]-g[d]); S[head][d]=sd; Y[head][d]=yd; sy+=sd*yd; }
        if (sy>1e-30) { rho[head]=1.0/sy; head=(head+1)%M; if (hist<M) hist++; }
        memcpy(u,un,n*sizeof(double)); memcpy(g,gn,n*sizeof(double));
        if (verbose && (it==1 || it%250==0 || it==P->max_iter)) {
            printf("  it=%5d t=%5.1fs V=%.12e |g|_2=%.3e step=%.2e mh=%.5f max|J-1|=%.5f\n",
                   it,omp_get_wtime()-t0,V,gnorm,step,mh,mJd); fflush(stdout);
        }
    }
    *vK_out=vK; *vh_out=vh;
    free_work(wk); free(u); free(un); free(g); free(gn); free(dir); free(q); free(sq); free(gf); free(gw); free(gt);
    for (int i=0;i<M;i++) { free(S[i]); free(Y[i]); } free(S); free(Y); free(rho); free(al);
}

int main(int argc, char **argv) {
    Params P={.a=0.25,.k=2*M_PI,.delta=0.05,.L=6.0,.p_base=0.1,.gamma=5.0/3.0,
              .sx=2.0,.ay=0.3,.sz=0.5,.over=2.0,.nx=20,.ny=15,.nz=14,
              .max_iter=4000,.m_lbfgs=50,.gtol=1e-10,.n_threads=4,.incomp=0};
    const char *init_path=NULL, *save_path=NULL, *axis_csv=NULL;
    int verbose=1, test_grad=0;
    for (int i=1;i<argc;i++) {
        if (!strcmp(argv[i],"-L")&&i+1<argc) P.L=atof(argv[++i]);
        else if (!strcmp(argv[i],"-delta")&&i+1<argc) P.delta=atof(argv[++i]);
        else if (!strcmp(argv[i],"-nx")&&i+1<argc) P.nx=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-ny")&&i+1<argc) P.ny=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-nz")&&i+1<argc) P.nz=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-over")&&i+1<argc) P.over=atof(argv[++i]);
        else if (!strcmp(argv[i],"-sx")&&i+1<argc) P.sx=atof(argv[++i]);
        else if (!strcmp(argv[i],"-ay")&&i+1<argc) P.ay=atof(argv[++i]);
        else if (!strcmp(argv[i],"-sz")&&i+1<argc) P.sz=atof(argv[++i]);
        else if (!strcmp(argv[i],"-maxit")&&i+1<argc) P.max_iter=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-m")&&i+1<argc) P.m_lbfgs=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-gtol")&&i+1<argc) P.gtol=atof(argv[++i]);
        else if (!strcmp(argv[i],"-nt")&&i+1<argc) P.n_threads=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-inc")) P.incomp=1;
        else if (!strcmp(argv[i],"-init")&&i+1<argc) init_path=argv[++i];
        else if (!strcmp(argv[i],"-save")&&i+1<argc) save_path=argv[++i];
        else if (!strcmp(argv[i],"-axis")&&i+1<argc) axis_csv=argv[++i];
        else if (!strcmp(argv[i],"-q")) verbose=0;
        else if (!strcmp(argv[i],"-testgrad")) test_grad=1;
        else { fprintf(stderr,"Unknown arg: %s\n",argv[i]); return 1; }
    }
    Comp *s=create_comp(&P);
    double *gp=(double*)calloc((size_t)s->nn*2,sizeof(double));
    if (init_path && load_interp(init_path,s,gp)) { if (verbose) printf("Loaded %s\n",init_path); }
    else init_guess(s,gp);
    double *u0=(double*)malloc(s->n_dofs*sizeof(double));
    for (int d=0;d<s->n_dofs;d++) u0[d]=gp[s->dof_node[d]*2+s->dof_comp[d]];
    unpack_u(s,u0,gp); free(u0);

    if (test_grad) {
        Work *wk=alloc_work(s);
        double *gf=(double*)malloc((size_t)s->nn*2*sizeof(double)), *gw=(double*)malloc((size_t)s->nn*2*sizeof(double));
        double *g=(double*)malloc(s->n_dofs*sizeof(double)), *u=(double*)malloc(s->n_dofs*sizeof(double)), *u2=(double*)malloc(s->n_dofs*sizeof(double));
        double *gt=(double*)malloc((size_t)s->nn*2*sizeof(double));
        for (int d=0;d<s->n_dofs;d++) u[d]=gp[s->dof_node[d]*2+s->dof_comp[d]];
        double V0,mh,mJ,mJd,vK,vh; eval_comp(s,gp,&V0,gf,&mh,&mJ,&mJd,&vK,&vh,wk,1); pack_grad(s,gf,gw,g);
        printf("  volK_err=%.2e volh_err=%.2e\n", fabs(vK-s->vol_exact)/s->vol_exact, fabs(vh-s->vol_exact)/s->vol_exact);
        double maxr=0;
        for (int t=0;t<24;t++) {
            int d=(t*(s->n_dofs/24+1))%s->n_dofs; double eps=1e-7;
            memcpy(u2,u,s->n_dofs*sizeof(double)); u2[d]+=eps; unpack_u(s,u2,gt);
            double Vp; eval_comp(s,gt,&Vp,NULL,&mh,&mJ,&mJd,NULL,NULL,wk,1);
            u2[d]-=2*eps; unpack_u(s,u2,gt);
            double Vm; eval_comp(s,gt,&Vm,NULL,&mh,&mJ,&mJd,NULL,NULL,wk,1);
            double fd=(Vp-Vm)/(2*eps), rel=fabs(fd-g[d])/(1e-12+fabs(fd)+fabs(g[d]));
            if (fabs(fd)>1e-7 && rel>maxr) maxr=rel;
            if (t<8) printf("  d=%d (c=%d): ana=%.10e fd=%.10e rel=%.2e\n", d, s->dof_comp[d], g[d], fd, rel);
        }
        printf("MAX REL GRAD ERR: %.3e\n", maxr);
        free_work(wk); free(gf); free(gw); free(g); free(u); free(u2); free(gt); free(gp); free_comp(s); return 0;
    }

    printf("HKT_COMP(incomp=%d): L=%.4f delta=%.4f (%d,%d,%d)->(%d,%d,%d) sx=%.2f ay=%.2f sz=%.2f\n",
           P.incomp, P.L, P.delta, s->nx, s->ny, s->nz, s->mx, s->my, s->mz, P.sx, P.ay, P.sz);
    double vK=0, vh=0;
    solve_lbfgs(s,gp,&P,verbose,&vK,&vh);
    diagnostics(s,gp,axis_csv,vK,vh);
    if (save_path) save_sol(save_path,s,gp);
    free(gp); free_comp(s); return 0;
}
