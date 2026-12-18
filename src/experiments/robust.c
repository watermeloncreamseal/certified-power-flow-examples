#include <stdio.h>
#include "../lib/ph.h"
#include "../lib/pf4.h"
// From a starting v (P=0), climb to maximise conditioning: min over real sols of |det J_theta| / (sum|b|)^3,
// subject to keeping 18 real solutions (checked with BOTH the homotopy and the Newton grid counter).
static unsigned long long rs = 99991ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static double cond(const double v[9], int *R){
    cx S[20][NV]; double md; int nc = ph_solve(v, R, &md, S); if (nc != 20) { *R = -1; return 0; }
    Params p; memset(&p,0,sizeof p); set_b(&p, v);
    double sc=0; for(int k=0;k<6;k++) sc+=fabs(v[k]);
    double mn = 1e300;
    for (int s=0;s<20;s++) if (defect(S[s]) < 1e-7) {
        double th[4] = {0, carg(S[s][0]), carg(S[s][1]), carg(S[s][2])}, f[3], J[3][3];
        eval(&p, th, f, J); double d = fabs(det3(J))/(sc*sc*sc); if (d < mn) mn = d;
    }
    return mn;
}
int main(int argc, char **argv){
    ph_init(3);
    double v[9]; for (int k=0;k<6;k++) v[k]=atof(argv[1+k]); v[6]=v[7]=v[8]=0;
    int R; double c = cond(v,&R); printf("start R=%d cond=%.3e\n", R, c);
    double step = 0.02;
    for (int it=0; it<6000; it++){
        double w[9]; memcpy(w,v,sizeof w); int k=(int)(urand()*6); w[k]+=step*nrand(); if(urand()<0.5){k=(int)(urand()*6); w[k]+=step*nrand();}
        double nb=0; for(int q=0;q<6;q++) nb+=fabs(w[q]); for(int q=0;q<6;q++) w[q]*=6/nb;
        int R2; double c2 = cond(w,&R2);
        if (R2==18 && c2 > c){ memcpy(v,w,sizeof w); c=c2; step=fmin(step*1.3,0.3);} else step=fmax(step*0.95,1e-4);
        if (it%1000==999){ printf("it %d cond=%.4e v=",it+1,c); for(int q=0;q<6;q++) printf("%.6f ",v[q]); printf("\n"); fflush(stdout);}
    }
    Params p; memset(&p,0,sizeof p); set_b(&p,v); double sl[64][3], md; int nn = count_real(&p, 40, sl, 64, &md);
    printf("final: homotopy R=%d, newton-grid R=%d\n", R, nn);
}
