// Lossless 4-bus all-PV power flow, unit voltages, bus 0 = slack (theta0 = 0).
// f_i(th) = sum_{j != i} b_ij sin(th_i - th_j) - P_i,  i = 1..3
#include <math.h>
#include <string.h>
#include <stdlib.h>

typedef struct { double b[4][4]; double P[4]; } Params;

static inline void eval(const Params *p, const double th[4], double f[3], double J[3][3]) {
    for (int i = 1; i <= 3; i++) {
        double s = -p->P[i], d = 0;
        for (int j = 0; j < 4; j++) if (j != i) {
            double a = th[i] - th[j];
            s += p->b[i][j] * sin(a);
            double c = p->b[i][j] * cos(a);
            d += c;
            if (j >= 1 && J) J[i-1][j-1] = -c;
        }
        f[i-1] = s;
        if (J) J[i-1][i-1] = d;
    }
}

static inline double det3(double J[3][3]) {
    return J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])
         - J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])
         + J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
}

static inline int solve3(double J[3][3], const double f[3], double dx[3]) {
    double D = det3(J);
    if (fabs(D) < 1e-300) return 0;
    for (int k = 0; k < 3; k++) {
        double M[3][3]; memcpy(M, J, sizeof M);
        for (int r = 0; r < 3; r++) M[r][k] = f[r];
        dx[k] = det3(M) / D;
    }
    return 1;
}

static inline double wrap(double x) { x = fmod(x, 2*M_PI); if (x < 0) x += 2*M_PI; return x; }
static inline double cdist(double a, double b) { double d = fabs(a-b); return d > M_PI ? 2*M_PI - d : d; }

// Find real solutions from an n^3 grid of starts. Returns count; stores sols (up to maxs).
static int count_real(const Params *p, int n, double sols[][3], int maxs, double *mindet) {
    int ns = 0; double md = 1e300;
    for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) for (int c = 0; c < n; c++) {
        double th[4] = {0, 2*M_PI*(a+0.5)/n, 2*M_PI*(b+0.5)/n, 2*M_PI*(c+0.5)/n};
        double f[3], J[3][3], dx[3];
        int ok = 0;
        for (int it = 0; it < 60; it++) {
            eval(p, th, f, J);
            if (!solve3(J, f, dx)) break;
            double nd = fabs(dx[0]) + fabs(dx[1]) + fabs(dx[2]);
            double t = nd > 1.0 ? 1.0/nd : 1.0;   // damping
            for (int k = 0; k < 3; k++) th[k+1] -= t*dx[k];
            if (nd < 1e-13) { ok = 1; break; }
        }
        if (!ok) continue;
        eval(p, th, f, J);
        if (fabs(f[0])+fabs(f[1])+fabs(f[2]) > 1e-9) continue;
        double x[3] = {wrap(th[1]), wrap(th[2]), wrap(th[3])};
        int dup = 0;
        for (int s = 0; s < ns; s++)
            if (cdist(x[0],sols[s][0])+cdist(x[1],sols[s][1])+cdist(x[2],sols[s][2]) < 1e-7) { dup = 1; break; }
        if (!dup && ns < maxs) {
            memcpy(sols[ns++], x, sizeof x);
            double d = fabs(det3(J)); if (d < md) md = d;
        }
    }
    if (mindet) *mindet = md;
    return ns;
}

static void set_b(Params *p, const double v[6]) {
    // order: b01 b02 b03 b12 b13 b23
    int Ii[6] = {0,0,0,1,1,2}, Jj[6] = {1,2,3,2,3,3};
    memset(p->b, 0, sizeof p->b);
    for (int k = 0; k < 6; k++) p->b[Ii[k]][Jj[k]] = p->b[Jj[k]][Ii[k]] = v[k];
}
