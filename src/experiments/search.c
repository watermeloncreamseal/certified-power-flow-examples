#include <stdio.h>
#include <time.h>
#include "../lib/pf4.h"
// Random sampling + hill climbing over (b, P) to maximise the number of real solutions.
// score = count + 2*exp(-ghost/eps), ghost = smallest nonzero local min of ||f|| (normalised).

static unsigned long long rs = 88172645463325252ULL;
static double urand() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0/9007199254740992.0); }
static double nrand() { double u = urand()+1e-300, v = urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }

// LM from grid: returns count of distinct zeros, and min nonzero local-min residual
static int analyze(const Params *p, int n, double *ghost) {
    double sols[64][3], gh[64][3]; int ns = 0, ng = 0; double best = 1e300;
    double scale = 0; for (int i=0;i<4;i++) for (int j=i+1;j<4;j++) scale += fabs(p->b[i][j]);
    for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) for (int c = 0; c < n; c++) {
        double th[4] = {0, 2*M_PI*(a+0.5)/n, 2*M_PI*(b+0.5)/n, 2*M_PI*(c+0.5)/n};
        double f[3], J[3][3], lam = 1e-3*scale*scale, r;
        eval(p, th, f, J); r = f[0]*f[0]+f[1]*f[1]+f[2]*f[2];
        int it;
        for (it = 0; it < 80; it++) {
            double A[3][3], g[3], dx[3];
            for (int i=0;i<3;i++){ g[i]=0; for(int k=0;k<3;k++) g[i]+=J[k][i]*f[k];
                for (int j=0;j<3;j++){ A[i][j]=0; for(int k=0;k<3;k++) A[i][j]+=J[k][i]*J[k][j]; } }
            int acc = 0;
            for (int tries = 0; tries < 12 && !acc; tries++) {
                double B[3][3]; memcpy(B, A, sizeof B); for (int i=0;i<3;i++) B[i][i] += lam;
                if (!solve3(B, g, dx)) { lam *= 10; continue; }
                double t2[4] = {0, th[1]-dx[0], th[2]-dx[1], th[3]-dx[2]}, f2[3], J2[3][3];
                eval(p, t2, f2, J2); double r2 = f2[0]*f2[0]+f2[1]*f2[1]+f2[2]*f2[2];
                if (r2 < r) { memcpy(th,t2,sizeof t2); memcpy(f,f2,sizeof f2); memcpy(J,J2,sizeof J2);
                              double dr = r - r2; r = r2; lam = fmax(lam*0.2, 1e-15); acc = 1;
                              if (r < 1e-26 || dr < 1e-16*scale*scale*(r+1e-30)) it = 1000; }
                else lam *= 10;
            }
            if (!acc) break;
        }
        double x[3] = {wrap(th[1]), wrap(th[2]), wrap(th[3])};
        double rn = sqrt(r)/scale;
        if (rn < 1e-10) {
            int dup = 0; for (int s=0;s<ns;s++) if (cdist(x[0],sols[s][0])+cdist(x[1],sols[s][1])+cdist(x[2],sols[s][2])<1e-6){dup=1;break;}
            if (!dup && ns < 64) memcpy(sols[ns++], x, sizeof x);
        } else if (rn < best) best = rn;
    }
    *ghost = best;
    return ns;
}

static void randparams(double v[9], int mode) {
    for (int k=0;k<6;k++) {
        if (mode==0) v[k] = nrand();
        else v[k] = (urand()<0.5?-1:1)*exp(3*(urand()-0.5)*2); // log-uniform over e^-3..e^3
    }
    double s = (urand()<0.3) ? 0 : urand()*1.5;
    for (int k=6;k<9;k++) v[k] = s*nrand();
}

static double score(const double v[9], int n, int *cnt, double *gh) {
    Params p; memset(&p,0,sizeof p); set_b(&p, v); for (int k=0;k<3;k++) p.P[k+1]=v[6+k];
    *cnt = analyze(&p, n, gh);
    return *cnt + 2.0*exp(-*gh/0.01);
}

int main(int argc, char **argv) {
    int nsamp = atoi(argv[1]), nclimb = atoi(argv[2]); rs ^= (unsigned long long)atoll(argv[3]) * 0x9E3779B97F4A7C15ULL;
    int hist[40] = {0};
    double topv[20][9], tops[20]; int ntop = 0;
    for (int s = 0; s < nsamp; s++) {
        double v[9]; randparams(v, s & 1); int c; double g;
        double sc = score(v, 10, &c, &g);
        if (c < 40) hist[c]++;
        // keep top 20 by score
        if (ntop < 20 || sc > tops[ntop-1]) {
            int pos = ntop < 20 ? ntop++ : 19;
            while (pos > 0 && tops[pos-1] < sc) { tops[pos]=tops[pos-1]; memcpy(topv[pos],topv[pos-1],sizeof topv[0]); pos--; }
            tops[pos]=sc; memcpy(topv[pos],v,sizeof v);
        }
    }
    printf("histogram of real-solution counts (%d samples):\n", nsamp);
    for (int c=0;c<40;c++) if (hist[c]) printf("  %2d: %d\n", c, hist[c]);
    fflush(stdout);
    // hill-climb from each top candidate
    for (int t = 0; t < ntop; t++) {
        double v[9]; memcpy(v, topv[t], sizeof v); int c; double g;
        double sc = score(v, 14, &c, &g), step = 0.1;
        for (int it = 0; it < nclimb; it++) {
            double w[9]; double nb = 0; for (int k=0;k<6;k++) nb += fabs(v[k]);
            for (int k=0;k<9;k++) w[k] = v[k] + step*nb/6*nrand()*(urand()<0.5?1:0.2);
            int c2; double g2; double s2 = score(w, 14, &c2, &g2);
            if (s2 >= sc) { memcpy(v,w,sizeof w); sc=s2; c=c2; g=g2; step *= 1.2; } else step *= 0.97;
            if (step < 1e-6) step = 0.05;
            if (c >= 18) break;
        }
        printf("climb %2d: count=%d ghost=%.3e  v=", t, c, g);
        for (int k=0;k<9;k++) printf("%.6g ", v[k]); printf("\n"); fflush(stdout);
    }
    return 0;
}
