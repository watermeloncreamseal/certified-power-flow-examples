#include <stdio.h>
#include <time.h>
#include "../lib/ph.h"
#include "../lib/pf4.h"
static unsigned long long rs = 88172645463325252ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(){
    printf("init: %d\n", ph_init(7));
    double v[9] = {1.612,-4.649,-5.472,-7.504,10.05,-13.571,0,0,0}; int R; double md;
    int nc = ph_solve(v, &R, &md, NULL); printf("paper: converged %d real %d\n", nc, R);
    int agree=0, full=0, T=500; clock_t c0=clock();
    for (int tr=0; tr<T; tr++){
        for(int k=0;k<6;k++) v[k]=nrand(); double s=urand()<0.5?0:0.5; for(int k=6;k<9;k++) v[k]=s*nrand();
        nc = ph_solve(v, &R, &md, NULL); if (nc==20) full++;
        Params pp; memset(&pp,0,sizeof pp); set_b(&pp,v); for(int k=0;k<3;k++) pp.P[k+1]=v[6+k];
        double sl[64][3], d; int c = count_real(&pp, 24, sl, 64, &d);
        if (c==R) agree++; else printf(" mismatch ph=%d(nc=%d) newton=%d\n", R, nc, c);
    }
    printf("agree %d/%d full %d/%d  %.2f ms each (incl newton check)\n", agree, T, full, T, 1000.0*(clock()-c0)/CLOCKS_PER_SEC/T);
}
