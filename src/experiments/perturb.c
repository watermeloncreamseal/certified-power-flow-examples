#include <stdio.h>
#include "../lib/ph.h"
#include "../lib/pf4.h"
static unsigned long long rs=4242ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(){
  ph_init(9); int hist[21]={0}; double best[9]; int bR=0;
  double eps[4]={0.3,0.1,0.03,0.01};
  for(int e=0;e<4;e++){ memset(hist,0,sizeof hist);
    for(int t=0;t<1500;t++){
      double v[9]={1,1,1,1,1,1,0,0,0}; for(int k=0;k<6;k++) v[k]+=eps[e]*nrand();
      if(urand()<0.5) for(int k=6;k<9;k++) v[k]=eps[e]*0.3*nrand();
      int R; double d; int nc=ph_solve(v,&R,&d,NULL);
      Params p; memset(&p,0,sizeof p); set_b(&p,v); for(int k=0;k<3;k++) p.P[k+1]=v[6+k];
      double sl[64][3],md; int Rn=count_real(&p,30,sl,64,&md);
      int Rx = nc==20 ? R : Rn; if (Rx>R && nc==20) Rx=R;
      if(Rn>Rx) Rx=Rn; hist[Rx>20?20:Rx]++;
      if(Rx>bR){bR=Rx; memcpy(best,v,sizeof v);}
    }
    printf("eps=%.2f:",eps[e]); for(int k=0;k<=20;k++) if(hist[k]) printf(" %d:%d",k,hist[k]); printf("\n"); fflush(stdout);
  }
  printf("best R=%d v=",bR); for(int k=0;k<9;k++) printf("%.9g ",best[k]); printf("\n");
}
