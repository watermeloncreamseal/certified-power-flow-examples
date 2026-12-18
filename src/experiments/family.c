#include <stdio.h>
#include "../lib/ph.h"
#include "../lib/pf4.h"
int main(){
  ph_init(5);
  double beta[6]={0.5,0.52,0.51,-0.49,-0.48,-0.5}, q[3]={0.15,0.15,0.15};
  double eps[]={0.3,0.1,0.03,0.01,0.003,0.001,0.0003,0.0001};
  for(int e=0;e<8;e++){
    double v[9]; for(int k=0;k<6;k++) v[k]=1+eps[e]*beta[k]; for(int k=0;k<3;k++) v[6+k]=pow(eps[e],1.5)*q[k];
    int R; double md; int nc=ph_solve(v,&R,&md,NULL);
    Params p; memset(&p,0,sizeof p); set_b(&p,v); for(int k=0;k<3;k++) p.P[k+1]=v[6+k];
    double sl[64][3], mdet; int Rn=count_real(&p,90,sl,64,&mdet);
    printf("eps=%-7g homotopy: %d/%d real   newton-grid(90^3): %d real\n",eps[e],R,nc,Rn);
  }
}
