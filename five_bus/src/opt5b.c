#include <stdio.h>
#include "pfn.h"
// Total-defect ES from given starting networks (one per line, NP numbers), with degeneracy penalty.
// usage: opt5b seed startfile evals_per_start
static unsigned long long rs;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static void normalize(double *v){ double nb=0; for(int k=0;k<NE;k++) nb+=fabs(v[k]); for(int k=0;k<NP;k++) v[k]*=NE/nb; }
static double D(const double *v, int *R){
    static cx S[NMAX][NV]; double ds; int nc=ph_solve(v,R,&ds,S); if(nc!=70) return 1e9;
    // penalty: solutions that are not fold partners (z <-> 1/conj z) closer than 0.05 in log-coordinates
    static cx L[NMAX][NA]; for(int q=0;q<70;q++) for(int i=0;i<NA;i++) L[q][i]=clog(S[q][i]);
    double mind=1e300;
    for(int q=0;q<70;q++){ int part=-1; double bp=1e300;
        for(int r=0;r<70;r++){ if(r==q) continue; double dd=0; for(int i=0;i<NA;i++){ cx t=L[r][i]+conj(L[q][i]); double im=remainder(cimag(t),2*M_PI); dd+=creal(t)*creal(t)+im*im; } if(dd<bp){bp=dd;part=r;} }
        for(int r=q+1;r<70;r++){ if(r==part) continue; double dd=0; for(int i=0;i<NA;i++){ cx t=L[r][i]-L[q][i]; double im=remainder(cimag(t),2*M_PI); dd+=creal(t)*creal(t)+im*im; } if(dd<mind) mind=dd; } }
    mind=sqrt(mind); if(mind<0.05) ds+=40*(0.05-mind);
    return ds;
}
int main(int argc,char**argv){
    rs=0xA24BAED4963EE407ULL*(atoll(argv[1])+1); int NEV=atoi(argv[3]); ph_init(atoi(argv[1])+3);
    FILE*fp=fopen(argv[2],"r"); double v[NP]; int si=0, maxR=0;
    while(1){ int ok=1; for(int k=0;k<NP;k++) if(fscanf(fp,"%lf",&v[k])!=1){ok=0;break;} if(!ok) break;
        normalize(v); int R; double f=D(v,&R); if(f>=1e9){ si++; continue; }
        double sig=0.05; int ev=0;
        while(ev<NEV){ double bw[NP], bf=1e300; int bR=0;
            for(int l=0;l<6;l++){ double u[NP]; for(int k=0;k<NP;k++) u[k]=v[k]+sig*nrand()*(k>=NE?0.3:1); normalize(u);
                int R2; double f2=D(u,&R2); ev++; if(R2>maxR) maxR=R2; if(f2<bf){bf=f2;memcpy(bw,u,sizeof u);bR=R2;} }
            if(bf<f){ f=bf; memcpy(v,bw,sizeof v); R=bR; sig*=1.25; } else sig*=0.88; if(sig<1e-6) sig=0.03;
            if(R==70) break; }
        printf("start %2d: D=%.4f R=%d v=",si++,f,R); for(int k=0;k<NP;k++) printf("%.9g ",v[k]); printf("\n"); fflush(stdout);
        if(R==70) printf("FOUND 70\n");
    }
    printf("max R seen %d\n",maxR);
}
