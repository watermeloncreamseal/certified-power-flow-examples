#include <stdio.h>
#include "../lib/ph.h"
// Minimise D(v) = sum over all 20 solutions of defect (0 for real). D = 0 <=> 20 real solutions.
// (1+lambda)-ES with step-size adaptation, restarts. usage: opt20 seed zeroP restarts evals
static unsigned long long rs;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static int zeroP;
static double det3(double J[3][3]){ return J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]); }
static int EI[6]={0,0,0,1,1,2}, EJ[6]={1,2,3,2,3,3};
static int feven(const double v[9]){
    int cnt=0;
    for(int m=0;m<8;m++){ int s[4]={1,(m&1)?-1:1,(m&2)?-1:1,(m&4)?-1:1}; double H[3][3]={{0}};
        for(int k=0;k<6;k++){ int i=EI[k], j=EJ[k]; double w=v[k]*s[i]*s[j];
            if(i>=1){H[i-1][i-1]+=w;} if(j>=1){H[j-1][j-1]+=w;} if(i>=1&&j>=1){H[i-1][j-1]-=w;H[j-1][i-1]-=w;} }
        // count negative eigenvalues via Sylvester-ish: use characteristic sign changes is messy; do Jacobi quickly
        double A[3][3]; memcpy(A,H,sizeof A);
        for(int sw=0;sw<50;sw++) for(int p=0;p<3;p++) for(int q=p+1;q<3;q++){ if(fabs(A[p][q])<1e-300) continue;
            double th=(A[q][q]-A[p][p])/(2*A[p][q]), t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)), c=1/sqrt(t*t+1), s2=t*c;
            for(int k=0;k<3;k++){ double a=A[k][p], b=A[k][q]; A[k][p]=c*a-s2*b; A[k][q]=s2*a+c*b; }
            for(int k=0;k<3;k++){ double a=A[p][k], b=A[q][k]; A[p][k]=c*a-s2*b; A[q][k]=s2*a+c*b; } }
        int neg=(A[0][0]<0)+(A[1][1]<0)+(A[2][2]<0); if(neg%2==0) cnt++; }
    return cnt;
}
static void normalize(double v[9]){ double nb=0; for(int k=0;k<6;k++) nb+=fabs(v[k]); for(int k=0;k<9;k++) v[k]*=6/nb; if(zeroP) v[6]=v[7]=v[8]=0; }
static double D(const double v[9], int *R){
    cx S[20][NV]; int r; double md; int nc=ph_solve(v,&r,&md,S); *R=r; if(nc!=20) return 1e9;
    double s=0; for(int q=0;q<20;q++){ double d=defect(S[q]); if(d>=1e-7) s+=d; }
    // degeneracy penalty: min distance (log-coords) between solutions that are not fold partners z <-> 1/conj(z)
    cx L[20][3]; for(int q=0;q<20;q++) for(int i=0;i<3;i++) L[q][i]=clog(S[q][i]);
    double mind=1e300;
    for(int q=0;q<20;q++){
        int part=-1; double bp=1e300;   // partner: image of q under z -> 1/conj(z) is -conj(log z)
        for(int r=0;r<20;r++){ if(r==q) continue; double dd=0; for(int i=0;i<3;i++){ cx t=L[r][i]+conj(L[q][i]); double im=cimag(t); im=remainder(im,2*M_PI); dd+=creal(t)*creal(t)+im*im; } if(dd<bp){bp=dd;part=r;} }
        for(int r=q+1;r<20;r++){ if(r==part) continue; double dd=0; for(int i=0;i<3;i++){ cx t=L[r][i]-L[q][i]; double im=remainder(cimag(t),2*M_PI); dd+=creal(t)*creal(t)+im*im; } if(dd<mind) mind=dd; }
    }
    mind=sqrt(mind); if(mind<0.08) s += 20*(0.08-mind);
    return s;
}
int main(int argc,char**argv){
    rs=0x9E3779B97F4A7C15ULL*(atoll(argv[1])+3); zeroP=atoi(argv[2]); int NR=atoi(argv[3]), NE=atoi(argv[4]);
    ph_init(atoll(argv[1])+101);
    const double seeds[4][9]={{-1.394369,1.454769,0.939567,-1.203718,0.168509,0.839067,0,0,0},
        {0.777616405,0.114595488,0.716203034,1.93681258,1.15274052,1.30203197,0,0,0},
        {1.612,-4.649,-5.472,-7.504,10.05,-13.571,0,0,0},
        {1.39100529,0.103568802,1.26917903,-1.0483846,-1.19634498,-0.9915173,0,0,0}};
    double gbest=1e300; int maxR=0;
    for(int r=0;r<NR;r++){
        double v[9];
        if(r<4){ memcpy(v,seeds[r],sizeof v); if(!zeroP) for(int k=6;k<9;k++) v[k]=0.02*nrand(); }
        else { for(int k=0;k<6;k++) v[k]= (r%2)? nrand() : (urand()<0.5?-1:1)*exp(3*(urand()-0.5)); for(int k=6;k<9;k++) v[k]=0.2*nrand(); }
        normalize(v); int R; double f=D(v,&R); if(f>=1e9) continue;
        double sig=0.15; int succ=0, evals=0;
        while(evals<NE){
            double bestw[9], bf=1e300; int bR=0;
            for(int l=0;l<6;l++){ double w[9]; for(int k=0;k<9;k++) w[k]=v[k]+sig*nrand()*(k>=6?0.3:1); normalize(w);
                int R2; double f2=D(w,&R2); evals++; if(R2>maxR) maxR=R2;
                if(f2<bf){ bf=f2; memcpy(bestw,w,sizeof w); bR=R2; } }
            if(bf<f){ f=bf; memcpy(v,bestw,sizeof v); R=bR; sig*=1.25; succ++; } else sig*=0.88;
            if(sig<1e-7) sig=0.05;
            if(f<1e-9){ break; }
        }
        if(f<gbest) gbest=f;
        printf("restart %3d: D=%.5f R=%d Feven=%d v=",r,f,R,feven(v)); for(int k=0;k<9;k++) printf("%.9g ",v[k]); printf("\n"); fflush(stdout);
        if(R==20){ printf("FOUND 20\n"); fflush(stdout); }
    }
    printf("global best D=%.6f, max R seen=%d\n", gbest, maxR);
}
