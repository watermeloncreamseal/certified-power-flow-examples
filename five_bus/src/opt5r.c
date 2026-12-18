#include <stdio.h>
#include "pfn.h"
// Total-defect minimisation for 5 buses.  mode 0: global (b, P);  mode 1: regime b=1+eps*beta, P=eps*q.
// usage: opt5 seed mode restarts evals [eps]
static unsigned long long rs;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static int mode; static double eps;
static void build(const double *w, double *v){        // w = search vector -> network params v
    if(mode==0){ double nb=0; for(int k=0;k<NE;k++) nb+=fabs(w[k]); for(int k=0;k<NP;k++) v[k]=w[k]*NE/nb; }
    else { static const double W[5]={1,1,1,1,2}; for(int k=0;k<NE;k++) v[k]=W[EI[k]]*W[EJ[k]]*(1+eps*w[k]); for(int k=NE;k<NP;k++) v[k]=pow(eps,1.5)*w[k]; }
}
static double D(const double *w, int *R){ double v[NP]; build(w,v); double ds; int nc=ph_solve(v,R,&ds,NULL); if(nc!=70) return 1e9; return ds; }
int main(int argc,char**argv){
    rs=0x9E3779B97F4A7C15ULL*(atoll(argv[1])+5); mode=atoi(argv[2]); int NR=atoi(argv[3]), NEV=atoi(argv[4]); eps=argc>5?atof(argv[5]):0.003;
    ph_init(atoi(argv[1])+7); int maxR=0;
    for(int r=0;r<NR;r++){
        double w[NP]; for(int k=0;k<NP;k++) w[k]= k<NE ? nrand() : (mode==0?0.3:0.5)*nrand();
        int R; double f=D(w,&R); if(f>=1e9){ r--; continue; }
        double sig=mode==0?0.15:0.4; int ev=0;
        while(ev<NEV){ double bw[NP], bf=1e300; int bR=0;
            for(int l=0;l<6;l++){ double u[NP]; for(int k=0;k<NP;k++) u[k]=w[k]+sig*nrand(); int R2; double f2=D(u,&R2); ev++;
                if(R2>maxR) maxR=R2; if(f2<bf){bf=f2; memcpy(bw,u,sizeof u); bR=R2;} }
            if(bf<f){ f=bf; memcpy(w,bw,sizeof w); R=bR; sig*=1.25; } else sig*=0.88; if(sig<1e-6) sig=0.1; }
        double v[NP]; build(w,v);
        printf("restart %3d: D=%.4f R=%d v=",r,f,R); for(int k=0;k<NP;k++) printf("%.8g ",v[k]); printf("\n"); fflush(stdout);
    }
    printf("max R seen %d\n",maxR);
}
