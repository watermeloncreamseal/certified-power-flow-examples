#include <stdio.h>
#include "pfn.h"
// Sample around structured 5-bus starting points.
static unsigned long long rs=4242ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static void report(const char *name, int *hist, int bad){ printf("%-60s", name); for(int k=0;k<=70;k++) if(hist[k]) printf(" %d:%d",k,hist[k]); printf("  [fail %d]\n",bad); fflush(stdout); }
int main(){
    ph_init(3);
    // (1) weak attachment of bus 4 to the certified 4-bus 20-solution network (buses 0..3)
    double b4[6]={1.0609,1.0233,1.0195,0.9803,0.9783,0.9377}, P4[3]={0.0041,0.00155,0.00019};
    double dl[3]={0.05,0.01,0.002};
    for(int di=0;di<3;di++){ int hist[71]={0},bad=0;
        for(int t=0;t<120;t++){ double v[NP]; int k=0;
            // edge order (0,1)(0,2)(0,3)(0,4)(1,2)(1,3)(1,4)(2,3)(2,4)(3,4)
            double c[4]; for(int j=0;j<4;j++) c[j]=dl[di]*(0.5+urand());
            v[0]=b4[0]; v[1]=b4[1]; v[2]=b4[2]; v[3]=c[0]; v[4]=b4[3]; v[5]=b4[4]; v[6]=c[1]; v[7]=b4[5]; v[8]=c[2]; v[9]=c[3];
            v[10]=P4[0]; v[11]=P4[1]; v[12]=P4[2]; v[13]=dl[di]*0.3*nrand(); (void)k;
            int R; double ds; if(ph_solve(v,&R,&ds,NULL)==70) hist[R]++; else bad++; }
        char nm[100]; sprintf(nm,"weak bus attached to 4-bus 20-network, delta=%g",dl[di]); report(nm,hist,bad); }
    // (2) rank-one degenerate point w=(1,1,1,1,2) and others, perturbed: b = w_i w_j (1 + eps*beta), P = eps^gamma q
    double W[3][5]={{1,1,1,1,2},{1,1,1,2,1},{1,1,1,1,1}};
    double eps=0.003; double gam[3]={1.0,1.5,2.0};
    for(int wi=0;wi<2;wi++) for(int gi=0;gi<3;gi++){ int hist[71]={0},bad=0;
        for(int t=0;t<200;t++){ double v[NP];
            for(int k=0;k<NE;k++) v[k]=W[wi][EI[k]]*W[wi][EJ[k]]*(1+eps*nrand());
            for(int k=NE;k<NP;k++) v[k]=pow(eps,gam[gi])*0.3*nrand();
            int R; double ds; if(ph_solve(v,&R,&ds,NULL)==70) hist[R]++; else bad++; }
        char nm[100]; sprintf(nm,"rank-one w=(%g,%g,%g,%g,%g), eps=%g, P~eps^%.1f",W[wi][0],W[wi][1],W[wi][2],W[wi][3],W[wi][4],eps,gam[gi]); report(nm,hist,bad); }
}
