#include <stdio.h>
#include "../lib/ph.h"
// From given starts, climb lexicographically on (R, -mindef). zeroP=1 keeps P=0.
static unsigned long long rs;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(int argc,char**argv){
  int zeroP=atoi(argv[1]), NS=atoi(argv[2]); rs=0x51ed27ULL*(zeroP+7); ph_init(17);
  FILE*f=fopen("starts18.txt","r"); double v[9]; int si=0;
  while(fscanf(f,"%lf %lf %lf %lf %lf %lf %lf %lf %lf",v,v+1,v+2,v+3,v+4,v+5,v+6,v+7,v+8)==9){
    int R; double d; ph_solve(v,&R,&d,NULL); double step=0.05; int maxR=R; double d0=d;
    for(int s=0;s<NS;s++){
      double w[9]; memcpy(w,v,sizeof w); int nk=1+(int)(urand()*3);
      for(int q=0;q<nk;q++){ int k=(int)(urand()*(zeroP?6:9)); w[k]+=step*nrand()*(k>=6?0.3:1); }
      double nb=0; for(int k=0;k<6;k++) nb+=fabs(w[k]); for(int k=0;k<9;k++) w[k]*=6/nb;
      int R2; double d2; if(ph_solve(w,&R2,&d2,NULL)!=20) continue;
      if(R2>R || (R2==R && d2<d)){ memcpy(v,w,sizeof w); R=R2; d=d2; step=fmin(step*1.3,0.5);} else step=fmax(step*0.93,1e-6);
      if(step<2e-6) step=0.05;
      if(R>maxR) maxR=R;
      if(R==20) break;
    }
    printf("start %d (P %s): defect %.3f -> %.3e, final R=%d  v=",si++,zeroP?"=0":"free",d0,d,R); for(int k=0;k<9;k++) printf("%.9g ",v[k]); printf("\n"); fflush(stdout);
  }
}
