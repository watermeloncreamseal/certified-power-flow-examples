#include <stdio.h>
#include "pfn.h"
// Near the rank-one degenerate point b = w w^T, classify the 70 complex solutions of
// b_ij = w_i w_j (1 + eps*beta_ij), P = eps^gam * q  by where they sit as eps -> 0:
// near an isolated flat point, near a cone point (flat with sum w*sigma = 0), or on the smooth part of the surface.
static unsigned long long rs=31415ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
int main(int argc,char**argv){
    ph_init(3); double w[NB]={1,1,1,1,2}; double eps=atof(argv[1]), gam=atof(argv[2]); int T=atoi(argv[3]);
    // flats: sigma in {+1,-1}^4 for buses 1..4
    int cone[16]; for(int m=0;m<16;m++){ double s=w[0]; for(int i=1;i<NB;i++) s+=w[i]*((m>>(i-1))&1?-1:1); cone[m]=fabs(s)<1e-12; }
    int nc_cone=0; for(int m=0;m<16;m++) nc_cone+=cone[m];
    printf("cone points: %d, isolated flats: %d\n", nc_cone, 16-nc_cone);
    double sumC=0,sumS=0,sumI=0; int maxRC=0,maxRS=0, histC[71]={0}, histS[71]={0}, histT[71]={0};
    for(int t=0;t<T;t++){
        double v[NP]; for(int k=0;k<NE;k++) v[k]=w[EI[k]]*w[EJ[k]]*(1+eps*nrand()); for(int k=NE;k<NP;k++) v[k]=pow(eps,gam)*0.3*nrand();
        static cx S[NMAX][NV]; int R; double ds; if(ph_solve(v,&R,&ds,S)!=70) continue;
        int nI=0,nC=0,nS=0,rC=0,rS=0,rI=0;
        for(int q=0;q<70;q++){
            double best=1e9; int bm=-1;
            for(int m=0;m<16;m++){ double d=0; for(int i=0;i<NA;i++){ cx L=clog(S[q][i]); double tgt=((m>>i)&1)?M_PI:0; double im=remainder(cimag(L)-tgt,2*M_PI); d+=creal(L)*creal(L)+im*im; } d=sqrt(d); if(d<best){best=d;bm=m;} }
            int real = defect(S[q])<1e-7;
            if(best<30*sqrt(eps)){ if(cone[bm]){ nC++; rC+=real; } else { nI++; rI+=real; } }
            else { nS++; rS+=real; }
        }
        sumC+=nC; sumS+=nS; sumI+=nI; histC[rC]++; histS[rS]++; histT[R]++;
        if(t<3) printf("  sample %d: isolated-flat region %d (real %d), cone regions %d (real %d), smooth part %d (real %d); total real %d\n",t,nI,rI,nC,rC,nS,rS,R);
    }
    printf("average complex counts: isolated %.2f, cones %.2f (per cone %.2f), smooth %.2f\n",sumI/T,sumC/T,sumC/T/nc_cone,sumS/T);
    printf("real in cone regions:"); for(int k=0;k<=70;k++) if(histC[k]) printf(" %d:%d",k,histC[k]); printf("\n");
    printf("real on smooth part: "); for(int k=0;k<=70;k++) if(histS[k]) printf(" %d:%d",k,histS[k]); printf("\n");
    printf("total real:          "); for(int k=0;k<=70;k++) if(histT[k]) printf(" %d:%d",k,histT[k]); printf("\n");
}
