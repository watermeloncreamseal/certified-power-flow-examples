#include <stdio.h>
#include "pfn.h"
static unsigned long long rs=777ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(int argc,char**argv){ ph_init(3); double eps=atof(argv[1]); int T=atoi(argv[2]);
  for(int mode=0;mode<3;mode++){ double qs = mode==0?0: (mode==1?0.3:1.0); int hist[71]={0}, bad=0;
    for(int t=0;t<T;t++){ double v[NP]; for(int k=0;k<NE;k++) v[k]=1+eps*nrand(); for(int k=NE;k<NP;k++) v[k]=eps*qs*nrand();
      int R; double ds; if(ph_solve(v,&R,&ds,NULL)==70) hist[R]++; else bad++; }
    printf("eps=%g, q-scale=%.1f: real counts (16 flats + zeros of omega):",eps,qs); for(int k=0;k<=70;k++) if(hist[k]) printf(" %d:%d",k,hist[k]); printf("  [failed %d]\n",bad); fflush(stdout); }
}
