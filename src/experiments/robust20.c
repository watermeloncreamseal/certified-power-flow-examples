#include <stdio.h>
#include "../lib/ph.h"
#include "../lib/pf4.h"
// keep R=20 (P free, b positive), maximise min normalised |det J| over the 20 solutions
static unsigned long long rs=4711ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static double cond(const double v[9], int *R){
    cx S[20][NV]; double md; if(ph_solve(v,R,&md,S)!=20){*R=-1;return 0;}
    Params p; memset(&p,0,sizeof p); set_b(&p,v); for(int k=0;k<3;k++) p.P[k+1]=v[6+k];
    double sc=0; for(int k=0;k<6;k++) sc+=fabs(v[k]); double mn=1e300;
    for(int s=0;s<20;s++) if(defect(S[s])<1e-7){ double th[4]={0,carg(S[s][0]),carg(S[s][1]),carg(S[s][2])},f[3],J[3][3];
        eval(&p,th,f,J); double d=fabs(det3(J))/(sc*sc*sc); if(d<mn) mn=d; }
    return mn;
}
int main(int argc,char**argv){
    ph_init(3); double v[9]; for(int k=0;k<9;k++) v[k]=atof(argv[1+k]); int R; double c=cond(v,&R);
    printf("start R=%d cond=%.3e\n",R,c); double step=0.01;
    for(int it=0;it<atoi(argv[10]);it++){
        double w[9]; memcpy(w,v,sizeof w); int k=(int)(urand()*9); w[k]+=step*nrand()*(k>=6?0.1:1);
        if(urand()<0.5){k=(int)(urand()*9); w[k]+=step*nrand()*(k>=6?0.1:1);}
        double nb=0; for(int q=0;q<6;q++) nb+=fabs(w[q]); for(int q=0;q<9;q++) w[q]*=6/nb;
        int R2; double c2=cond(w,&R2);
        if(R2==20&&c2>c){memcpy(v,w,sizeof w);c=c2;step=fmin(step*1.3,0.2);} else step=fmax(step*0.95,1e-5);
        if(it%2000==1999){printf("it %d cond=%.4e v=",it+1,c); for(int q=0;q<9;q++) printf("%.8f ",v[q]); printf("\n"); fflush(stdout);}
    }
}
