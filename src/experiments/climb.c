#include <stdio.h>
#include <time.h>
#include "../lib/ph.h"
// usage: climb seed restarts steps zeroP
static unsigned long long rs;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static int better(int R1,double d1,int R2,double d2){ return R1>R2 || (R1==R2 && d1<d2); }
int main(int argc,char**argv){
    rs = 0x9E3779B97F4A7C15ULL * (atoll(argv[1])+1); int NR=atoi(argv[2]), NS=atoi(argv[3]), zeroP=atoi(argv[4]);
    ph_init(atoll(argv[1])+11);
    int hist[21]={0}; int bestR=0; double bestd=1e300, bestv[9];
    for (int r=0;r<NR;r++){
        double v[9]; int mode = r%3;
        for(int k=0;k<6;k++) v[k] = mode==0 ? nrand() : (urand()<0.5?-1:1)*exp(4*(urand()-0.5)*(mode==1?1:2));
        double nb=0; for(int k=0;k<6;k++) nb+=fabs(v[k]); for(int k=0;k<6;k++) v[k]*=6/nb;
        for(int k=6;k<9;k++) v[k] = zeroP?0:0.3*nrand();
        int R; double d; if (ph_solve(v,&R,&d,NULL)!=20) continue;
        double step=0.1;
        for (int s=0;s<NS;s++){
            double w[9]; memcpy(w,v,sizeof w);
            int nk = 1+ (int)(urand()*3);
            for(int q=0;q<nk;q++){ int k = (int)(urand()*(zeroP?6:9)); w[k] += step*nrand(); }
            double nb2=0; for(int k=0;k<6;k++) nb2+=fabs(w[k]); for(int k=0;k<9;k++) w[k]*=6/nb2;
            int R2; double d2; if (ph_solve(w,&R2,&d2,NULL)!=20) continue;
            if (better(R2,d2,R,d) || (R2==R && d2 < d*1.0)) { memcpy(v,w,sizeof w); R=R2; d=d2; step=fmin(step*1.3,1.0);} else step=fmax(step*0.9,1e-5);
        }
        hist[R]++;
        if (better(R,d,bestR,bestd)){ bestR=R; bestd=d; memcpy(bestv,v,sizeof v); }
        printf("restart %d: R=%d mindef=%.3e v=",r,R,d); for(int k=0;k<9;k++) printf("%.9g ",v[k]); printf("\n"); fflush(stdout);
    }
    printf("final hist:"); for(int k=0;k<=20;k++) if(hist[k]) printf(" %d:%d",k,hist[k]); printf("\nBEST R=%d d=%.3e\n",bestR,bestd);
}
