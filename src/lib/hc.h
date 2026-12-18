// Total-degree homotopy for lossless 4-bus PV power flow.
// Vars z = (x1,x2,x3,y1,y2,y3), x_i = e^{i th_i}, y_i = 1/x_i, x0 = y0 = 1.
// F_i   = sum_{j!=i} b_ij (x_i y_j - x_j y_i) - 2i P_i      (i = 1..3)
// F_3+i = x_i y_i - 1
#include <complex.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
typedef double complex cx;
#define NV 6

typedef struct { double b[4][4]; double P[4]; } HParams;

static void Fsys(const HParams *p, const cx z[NV], cx F[NV], cx J[NV][NV]) {
    cx x[4] = {1, z[0], z[1], z[2]}, y[4] = {1, z[3], z[4], z[5]};
    if (J) memset(J, 0, sizeof(cx)*NV*NV);
    for (int i = 1; i <= 3; i++) {
        cx s = -2*I*p->P[i];
        for (int j = 0; j < 4; j++) if (j != i) {
            double b = p->b[i][j];
            s += b*(x[i]*y[j] - x[j]*y[i]);
            if (J) {
                J[i-1][i-1] += b*y[j];          // d/dx_i
                J[i-1][3+i-1] += -b*x[j];       // d/dy_i
                if (j >= 1) { J[i-1][j-1] += -b*y[i]; J[i-1][3+j-1] += b*x[i]; }
            }
        }
        F[i-1] = s;
        F[3+i-1] = x[i]*y[i] - 1;
        if (J) { J[3+i-1][i-1] = y[i]; J[3+i-1][3+i-1] = x[i]; }
    }
}

static int lsolve(cx A[NV][NV], cx b[NV], cx x[NV]) {
    cx M[NV][NV+1];
    for (int i=0;i<NV;i++){ for(int j=0;j<NV;j++) M[i][j]=A[i][j]; M[i][NV]=b[i]; }
    for (int c=0;c<NV;c++){
        int pv=c; double mx=cabs(M[c][c]);
        for(int r=c+1;r<NV;r++) if(cabs(M[r][c])>mx){mx=cabs(M[r][c]);pv=r;}
        if (mx < 1e-300) return 0;
        if (pv!=c) for(int j=0;j<=NV;j++){cx t=M[c][j];M[c][j]=M[pv][j];M[pv][j]=t;}
        for(int r=c+1;r<NV;r++){ cx f=M[r][c]/M[c][c]; for(int j=c;j<=NV;j++) M[r][j]-=f*M[c][j]; }
    }
    for (int i=NV-1;i>=0;i--){ cx s=M[i][NV]; for(int j=i+1;j<NV;j++) s-=M[i][j]*x[j]; x[i]=s/M[i][i]; }
    return 1;
}

static const cx GAMMA = 0.6234898 + 0.7818315*I;   // generic unit complex

// H(z,t) = (1-t)*GAMMA*G(z) + t*F(z),  G_k = z_k^2 - 1
static void Hsys(const HParams *p, const cx z[NV], double t, cx H[NV], cx Hz[NV][NV], cx Ht[NV]) {
    cx F[NV], J[NV][NV]; Fsys(p, z, F, J);
    for (int k=0;k<NV;k++){
        cx G = z[k]*z[k]-1;
        H[k] = (1-t)*GAMMA*G + t*F[k];
        if (Ht) Ht[k] = F[k] - GAMMA*G;
        if (Hz) for(int j=0;j<NV;j++) Hz[k][j] = t*J[k][j] + (j==k ? (1-t)*GAMMA*2*z[k] : 0);
    }
}

static double nrm(const cx v[NV]){ double s=0; for(int k=0;k<NV;k++) s+=creal(v[k]*conj(v[k])); return sqrt(s); }

// track one path; returns 1 if converged to finite solution at t=1
static int track(const HParams *p, cx z[NV]) {
    double t = 0, h = 0.02;
    cx H[NV], Hz[NV][NV], Ht[NV], dz[NV], zp[NV], r[NV];
    int steps = 0;
    while (t < 1 && steps < 4000) {
        steps++;
        if (t + h > 1) h = 1 - t;
        // RK4-ish predictor (2 stage midpoint)
        Hsys(p, z, t, H, Hz, Ht); for(int k=0;k<NV;k++) r[k]=-Ht[k];
        if (!lsolve(Hz, r, dz)) return 0;
        for (int k=0;k<NV;k++) zp[k] = z[k] + 0.5*h*dz[k];
        Hsys(p, zp, t+0.5*h, H, Hz, Ht); for(int k=0;k<NV;k++) r[k]=-Ht[k];
        if (!lsolve(Hz, r, dz)) { h *= 0.5; continue; }
        for (int k=0;k<NV;k++) zp[k] = z[k] + h*dz[k];
        // corrector
        int ok = 0; double nt = t + h;
        for (int it = 0; it < 4; it++) {
            Hsys(p, zp, nt, H, Hz, NULL);
            if (!lsolve(Hz, H, dz)) break;
            for (int k=0;k<NV;k++) zp[k] -= dz[k];
            double rel = nrm(dz)/(1+nrm(zp));
            if (rel < 1e-9) { ok = 1; break; }
            if (it == 0 && rel > 0.1) break;
        }
        if (ok) { memcpy(z, zp, sizeof zp); t = nt; h = fmin(h*1.6, 0.1); }
        else { h *= 0.5; if (h < 1e-12) return 0; }
        if (nrm(z) > 1e7) return 0;   // diverging
    }
    if (t < 1) return 0;
    // final Newton polish on F
    for (int it = 0; it < 8; it++) {
        cx F[NV], J[NV][NV]; Fsys(p, z, F, J);
        if (!lsolve(J, F, dz)) return 0;
        for (int k=0;k<NV;k++) z[k] -= dz[k];
        if (nrm(dz) < 1e-13*(1+nrm(z))) break;
    }
    cx F[NV]; Fsys(p, z, F, NULL);
    return nrm(F) < 1e-8*(1+nrm(z)) && nrm(z) < 1e6;
}

// Solve: returns number of distinct finite solutions; sols out (max 64)
static int solve_all(const HParams *p, cx sols[][NV]) {
    int ns = 0;
    for (int m = 0; m < 64; m++) {
        cx z[NV]; for (int k=0;k<NV;k++) z[k] = (m>>k)&1 ? -1 : 1;
        if (!track(p, z)) continue;
        int dup = 0;
        for (int s=0;s<ns;s++){ cx d[NV]; for(int k=0;k<NV;k++) d[k]=z[k]-sols[s][k]; if (nrm(d) < 1e-6*(1+nrm(z))) {dup=1;break;} }
        if (!dup) memcpy(sols[ns++], z, sizeof z);
    }
    return ns;
}

// realness defect: max_i |log|x_i|| (0 for physical solutions)
static double defect(const cx z[NV]) {
    double d = 0; for (int i=0;i<3;i++){ double a = fabs(log(cabs(z[i]))); if (a>d) d=a; } return d;
}

static void hset(HParams *p, const double v[9]) {
    int I1[6]={0,0,0,1,1,2}, J1[6]={1,2,3,2,3,3};
    memset(p, 0, sizeof *p);
    for (int k=0;k<6;k++) p->b[I1[k]][J1[k]] = p->b[J1[k]][I1[k]] = v[k];
    for (int k=0;k<3;k++) p->P[k+1] = v[6+k];
}
