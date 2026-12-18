#include <stdio.h>
#include "../lib/ph.h"
static unsigned long long rs=99ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(){ ph_init(5); int hist[21]={0};
  for(int t=0;t<3000;t++){ double v[9]; for(int k=0;k<6;k++) v[k]=1+1e-3*nrand(); v[6]=v[7]=v[8]=0;
    int R; double d; if(ph_solve(v,&R,&d,NULL)==20) hist[R]++; }
  printf("P=0, b = 1 + 1e-3*N(0,1): distribution of real counts:"); for(int k=0;k<=20;k++) if(hist[k]) printf(" %d:%d",k,hist[k]); printf("\n"); }
