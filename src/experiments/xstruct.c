#include <stdio.h>
#include "../lib/ph.h"
// For P=0: classify the 12 nonflat solutions by X_ij = (x_i y_j + x_j y_i)/2.
static unsigned long long rs = 1234567ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
// eigenvalues of symmetric 4x4 via Jacobi
static void jacobi(double A[4][4], double ev[4]){
    for(int sw=0;sw<60;sw++){ double off=0; for(int i=0;i<4;i++)for(int j=i+1;j<4;j++) off+=A[i][j]*A[i][j]; if(off<1e-22)break;
      for(int p=0;p<4;p++)for(int q=p+1;q<4;q++){ if(fabs(A[p][q])<1e-300)continue; double th=(A[q][q]-A[p][p])/(2*A[p][q]);
        double t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)); double c=1/sqrt(t*t+1), s=t*c;
        for(int k=0;k<4;k++){ double akp=A[k][p], akq=A[k][q]; A[k][p]=c*akp-s*akq; A[k][q]=s*akp+c*akq; }
        for(int k=0;k<4;k++){ double apk=A[p][k], aqk=A[q][k]; A[p][k]=c*apk-s*aqk; A[q][k]=s*apk+c*aqk; } } }
    for(int i=0;i<4;i++) ev[i]=A[i][i];
}
int main(){
    ph_init(5);
    int tab[7][7][7]; memset(tab,0,sizeof tab); int T=3000;
    for(int tr=0;tr<T;tr++){
        double v[9]; for(int k=0;k<6;k++) v[k]=nrand()*(urand()<0.3?5:1); v[6]=v[7]=v[8]=0;
        cx S[20][NV]; int R; double md; if(ph_solve(v,&R,&md,S)!=20) continue;
        // collect nonflat solutions (some x_i not real ±1)
        double Xs[20][4][4]; int nX=0, nrealX=0, npsd=0, nindef=0, ncomplexX=0;
        for(int s=0;s<20;s++){
            cx x[4]={1,S[s][0],S[s][1],S[s][2]}, y[4]={1,S[s][3],S[s][4],S[s][5]};
            int flat=1; for(int i=1;i<4;i++) if(cabs(x[i]-1)>1e-6 && cabs(x[i]+1)>1e-6) flat=0;
            if(flat) continue;
            cx X[4][4]; double im=0; for(int i=0;i<4;i++)for(int j=0;j<4;j++){ X[i][j]=(x[i]*y[j]+x[j]*y[i])/2; im=fmax(im,fabs(cimag(X[i][j]))); }
            // dedupe (pairs give same X)
            int dup=0; for(int q=0;q<nX;q++){ double d=0; for(int i=0;i<4;i++)for(int j=0;j<4;j++) d+=fabs(creal(X[i][j])-Xs[q][i][j]); if(d<1e-6 && im<1e-7){dup=1;break;} }
            if (im > 1e-7) { ncomplexX++; continue; }
            if(dup) continue;
            for(int i=0;i<4;i++)for(int j=0;j<4;j++) Xs[nX][i][j]=creal(X[i][j]);
            double A[4][4]; memcpy(A,Xs[nX],sizeof A); double ev[4]; jacobi(A,ev);
            double mn=1e9; for(int i=0;i<4;i++) mn=fmin(mn,ev[i]);
            nX++; if(mn>-1e-7) npsd++; else nindef++;
        }
        // npsd = real pairs, nindef = real-X hyperbolic, ncomplexX/2 = genuinely complex X (they come in conj pairs of X? count solutions)
        int nc = ncomplexX; // number of solutions with complex X
        if(npsd<7&&nindef<7&&nc/2<7) tab[npsd][nindef][nc/2]++;
    }
    printf("(#PSD X, #indefinite real X, #complex-X solutions/2): frequency\n");
    for(int a=0;a<7;a++)for(int b=0;b<7;b++)for(int c=0;c<7;c++) if(tab[a][b][c]) printf("  (%d,%d,%d): %d\n",a,b,c,tab[a][b][c]);
}
