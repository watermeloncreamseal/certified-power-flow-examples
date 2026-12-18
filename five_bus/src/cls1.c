#include <stdio.h>
#include "pfn.h"
int main(int argc,char**argv){ ph_init(3); double eps=atof(argv[1]); double v[NP]; for(int k=0;k<NP;k++) v[k]=atof(argv[2+k]);
  double w[NB]={1,1,1,1,2}; static cx S[NMAX][NV]; int R; double ds; int nc=ph_solve(v,&R,&ds,S);
  int cone[16]; for(int m=0;m<16;m++){ double s=w[0]; for(int i=1;i<NB;i++) s+=w[i]*((m>>(i-1))&1?-1:1); cone[m]=fabs(s)<1e-12; }
  int per[16]={0}, perR[16]={0}, nS=0, rS=0;
  for(int q=0;q<nc;q++){ double best=1e9; int bm=-1;
    for(int m=0;m<16;m++){ double d=0; for(int i=0;i<NA;i++){ cx L=clog(S[q][i]); double tgt=((m>>i)&1)?M_PI:0; double im=remainder(cimag(L)-tgt,2*M_PI); d+=creal(L)*creal(L)+im*im; } d=sqrt(d); if(d<best){best=d;bm=m;} }
    int real=defect(S[q])<1e-7; if(best<30*sqrt(eps)){ per[bm]++; perR[bm]+=real; } else { nS++; rS+=real; } }
  printf("total %d tracked, %d real\n",nc,R); int ci=0,ii=0,ir=0;
  for(int m=0;m<16;m++){ if(cone[m]) printf("  cone %d: %d complex, %d real\n",ci++,per[m],perR[m]); else { ii+=per[m]; ir+=perR[m]; } }
  printf("  isolated flats: %d complex, %d real\n  smooth part: %d complex, %d real\n",ii,ir,nS,rS); }
