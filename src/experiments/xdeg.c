#include <stdio.h>
#include "../lib/ph.h"
// P = 0. Test: (1) torus identity  sum_flat sgn det L_c(s) + sum_trig sgn det HessE = 0
//              (2) deg_inf(s) := sgn det L_c(s) + sum_{hyp sols in sector s} sgn det HessG_s
//                  depends only on the sign pattern of c = b o s s^T ?
static unsigned long long rs = 31337ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static double det3(double J[3][3]){ return J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]); }
static int EI[6]={0,0,0,1,1,2}, EJ[6]={1,2,3,2,3,3};
// grounded Laplacian-type Hessian with weights w_ij * g(i,j)
static double hessdet(double c[4][4], double ph[4], int hyper){
    double H[3][3]={{0}};
    for(int i=1;i<4;i++) for(int j=0;j<4;j++) if(j!=i){
        double w = c[i][j] * (hyper ? cosh(ph[i]-ph[j]) : cos(ph[i]-ph[j]));
        H[i-1][i-1]+=w; if(j>=1) H[i-1][j-1]-=w; }
    return det3(H);
}
int main(int argc,char**argv){
    int T = atoi(argv[1]); ph_init(21);
    // deg table indexed by 6-bit sign pattern of c: store first seen value, count conflicts
    int degv[64], seen[64]={0}, conflict[64]={0}, nobs[64]={0};
    int torus_ok=0, torus_bad=0, done=0;
    int abc[7][7][7]; memset(abc,0,sizeof abc);
    for(int t=0;t<T;t++){
        double v[9]; for(int k=0;k<6;k++) v[k]=nrand()*(urand()<0.3?4:1); v[6]=v[7]=v[8]=0;
        cx S[20][NV]; int R; double md; if(ph_solve(v,&R,&md,S)!=20) continue;
        double b[4][4]={{0}}; for(int k=0;k<6;k++) b[EI[k]][EJ[k]]=b[EJ[k]][EI[k]]=v[k];
        int sec[8]; for(int m=0;m<8;m++) sec[m]=0;  // sum of hyp signs per sector
        int trigsum=0, na=0, nb=0, nc=0, bad=0;
        for(int q=0;q<20;q++){
            cx x[4]={1,S[q][0],S[q][1],S[q][2]};
            int unit=1, realx=1; for(int i=1;i<4;i++){ if(fabs(cabs(x[i])-1)>1e-7) unit=0; if(fabs(cimag(x[i]))>1e-7*cabs(x[i])) realx=0; }
            if(unit && realx) continue;                  // flat
            if(unit){ double th[4]={0,carg(x[1]),carg(x[2]),carg(x[3])};
                      double d=hessdet(b,th,0); trigsum += d>0?1:-1; na++; }
            else if(realx){ int m=0; double phi[4]={0,0,0,0}; double c[4][4];
                      for(int i=1;i<4;i++){ if(creal(x[i])<0) m|=1<<(i-1); phi[i]=-log(fabs(creal(x[i]))); }
                      int s[4]={1,(m&1)?-1:1,(m&2)?-1:1,(m&4)?-1:1};
                      for(int i=0;i<4;i++)for(int j=0;j<4;j++) c[i][j]=b[i][j]*s[i]*s[j];
                      double d=hessdet(c,phi,1); sec[m] += d>0?1:-1; nb++; }
            else nc++;
        }
        int flatsum=0;
        for(int m=0;m<8;m++){
            int s[4]={1,(m&1)?-1:1,(m&2)?-1:1,(m&4)?-1:1}; double c[4][4], z[4]={0,0,0,0};
            for(int i=0;i<4;i++)for(int j=0;j<4;j++) c[i][j]=b[i][j]*s[i]*s[j];
            int sg = hessdet(c,z,1)>0?1:-1; flatsum+=sg;
            int deg = sg + sec[m];
            int key=0; for(int k=0;k<6;k++) if(c[EI[k]][EJ[k]]<0) key|=1<<k;
            nobs[key]++;
            if(!seen[key]){ seen[key]=1; degv[key]=deg; } else if(degv[key]!=deg) conflict[key]++;
        }
        if(flatsum+trigsum==0) torus_ok++; else torus_bad++;
        abc[na/2][nb/2][nc/4<7?nc/4:6]++; done++;
    }
    printf("samples %d; torus identity holds %d, fails %d\n", done, torus_ok, torus_bad);
    int tc=0; for(int k=0;k<64;k++) tc+=conflict[k];
    printf("deg_inf conflicts across sign patterns: %d\n", tc);
    printf("sign pattern of c (bit k = edge k negative; edges 01,02,03,12,13,23): deg_inf [observations, conflicts]\n");
    for(int k=0;k<64;k++) if(seen[k]) printf("  %2d %c%c%c%c%c%c : %+d  [%d, %d]\n",k,
        (k&1)?'-':'+',(k&2)?'-':'+',(k&4)?'-':'+',(k&8)?'-':'+',(k&16)?'-':'+',(k&32)?'-':'+',degv[k],nobs[k],conflict[k]);
}
