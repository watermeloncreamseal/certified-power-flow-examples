#include <stdio.h>
#include "../lib/ph.h"
static unsigned long long rs=777ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(){
  ph_init(9);
  // gauge classes: flip signs of edges b12,b13,b23 (indices 3,4,5) -> frustration of triangles
  for(int m=0;m<8;m++){
    double sg[6]={1,1,1,(m&1)?-1:1,(m&2)?-1:1,(m&4)?-1:1};
    int fr = (sg[0]*sg[1]*sg[3]<0)+(sg[0]*sg[2]*sg[4]<0)+(sg[1]*sg[2]*sg[5]<0)+(sg[3]*sg[4]*sg[5]<0);
    for(int e=0;e<2;e++){ double eps = e? 0.05:0.4; int hist[21]={0};
      for(int t=0;t<700;t++){ double v[9]; for(int k=0;k<6;k++) v[k]=sg[k]*(1+eps*nrand()); v[6]=v[7]=v[8]=0;
        if(t%2) for(int k=6;k<9;k++) v[k]=0.2*eps*nrand();
        int R; double d; if(ph_solve(v,&R,&d,NULL)==20) hist[R]++; }
      printf("signs b12,b13,b23 = %+g %+g %+g (frustrated triangles=%d) eps=%.2f:",sg[3],sg[4],sg[5],fr,eps);
      for(int k=0;k<=20;k++) if(hist[k]) printf(" %d:%d",k,hist[k]); printf("\n"); fflush(stdout); }
  }
}
