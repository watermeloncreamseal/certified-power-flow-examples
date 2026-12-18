#include <stdio.h>
#include <time.h>
#include "pfn.h"
static unsigned long long rs=12345ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(int argc,char**argv){
    clock_t c0=clock(); int n0=ph_init(3); printf("start system: %d finite solutions at random complex params (expect 70), %.1fs\n", n0, (double)(clock()-c0)/CLOCKS_PER_SEC);
    int T=atoi(argv[1]), agree=0, full=0, hist[71]={0}; c0=clock(); double tph=0;
    for(int t=0;t<T;t++){
        double v[NP]; for(int k=0;k<NE;k++) v[k]=nrand(); double s=urand()<0.5?0:0.3; for(int k=NE;k<NP;k++) v[k]=s*nrand();
        clock_t a=clock(); int R; double ds; int nc=ph_solve(v,&R,&ds,NULL); tph+=(double)(clock()-a)/CLOCKS_PER_SEC;
        if(nc==70) full++; hist[R]++;
        if(t<40){ RParams p; rset(&p,v); static double sl[200][NA]; int Rn=count_real_grid(&p,14,sl,200); if(Rn==R) agree++; else printf("  mismatch: homotopy %d (nc=%d) vs grid %d\n",R,nc,Rn); }
    }
    printf("all-70 tracked: %d/%d; homotopy vs Newton grid agree on first 40: %d/40; %.1f ms per homotopy solve\n", full, T, agree, 1000*tph/T);
    printf("real-count distribution:"); for(int k=0;k<=70;k++) if(hist[k]) printf(" %d:%d",k,hist[k]); printf("\n");
}
