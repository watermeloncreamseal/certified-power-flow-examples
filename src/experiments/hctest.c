#include <stdio.h>
#include <time.h>
#include "../lib/hc.h"
#include "../lib/pf4.h"
static unsigned long long rs = 88172645463325252ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(){
    double v[9] = {1.612,-4.649,-5.472,-7.504,10.05,-13.571,0,0,0};
    HParams hp; hset(&hp, v); cx S[64][NV];
    int n = solve_all(&hp, S); int R=0; for(int s=0;s<n;s++) if(defect(S[s])<1e-8) R++;
    printf("paper example: %d finite complex, %d real\n", n, R);
    // cross-check against torus Newton counter on random params
    int agree=0, tot=0, n20=0; clock_t c0=clock();
    for (int trial=0; trial<300; trial++){
        for(int k=0;k<6;k++) v[k]=nrand(); double s=urand()<0.5?0:0.5; for(int k=6;k<9;k++) v[k]=s*nrand();
        hset(&hp, v); n = solve_all(&hp, S); R=0; for(int q=0;q<n;q++) if(defect(S[q])<1e-8) R++;
        if (n==20) n20++;
        Params pp; memset(&pp,0,sizeof pp); set_b(&pp,v); for(int k=0;k<3;k++) pp.P[k+1]=v[6+k];
        double sl[64][3], md; int c = count_real(&pp, 24, sl, 64, &md);
        tot++; if (c==R) agree++; else printf("  mismatch: hc=%d (n=%d) newton=%d\n", R, n, c);
    }
    printf("agree %d/%d, all-20-found %d/%d, %.2f ms per solve\n", agree, tot, n20, tot, 1000.0*(clock()-c0)/CLOCKS_PER_SEC/tot);
}
