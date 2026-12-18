// Lossless NB-bus all-PV power flow (complete graph), unit voltages, bus 0 = slack.
// f_i(th) = sum_{j != i} b_ij sin(th_i - th_j) - P_i,  i = 1..NB-1.
// Parameters vector v: the NB(NB-1)/2 edge weights in order (0,1),(0,2),...,(NB-2,NB-1), then P_1..P_{NB-1}.
#ifndef NB
#define NB 5
#endif
#include <complex.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#define NA (NB-1)                 // angles
#define NE (NB*(NB-1)/2)          // edges
#define NP (NE+NA)                // parameters
#define NV (2*NA)                 // homotopy variables (x_i, y_i)
typedef double complex cx;

static int EI[NE], EJ[NE];
static void edges_init(void){ int k=0; for(int i=0;i<NB;i++) for(int j=i+1;j<NB;j++){ EI[k]=i; EJ[k]=j; k++; } }

// ---------------- real Newton-grid counter ----------------
typedef struct { double b[NB][NB]; double P[NB]; } RParams;
static void rset(RParams *p, const double *v){ memset(p,0,sizeof *p); for(int k=0;k<NE;k++) p->b[EI[k]][EJ[k]]=p->b[EJ[k]][EI[k]]=v[k]; for(int i=1;i<NB;i++) p->P[i]=v[NE+i-1]; }
static void reval(const RParams *p, const double th[NB], double f[NA], double J[NA][NA]){
    if (J) memset(J,0,sizeof(double)*NA*NA);
    for(int i=1;i<NB;i++){ double s=-p->P[i];
        for(int j=0;j<NB;j++) if(j!=i){ double a=th[i]-th[j]; s+=p->b[i][j]*sin(a);
            if(J){ double c=p->b[i][j]*cos(a); J[i-1][i-1]+=c; if(j>=1) J[i-1][j-1]-=c; } }
        f[i-1]=s; }
}
static int rsolve(double A[NA][NA], const double b[NA], double x[NA]){
    double M[NA][NA+1]; for(int i=0;i<NA;i++){ for(int j=0;j<NA;j++) M[i][j]=A[i][j]; M[i][NA]=b[i]; }
    for(int c=0;c<NA;c++){ int pv=c; for(int r=c+1;r<NA;r++) if(fabs(M[r][c])>fabs(M[pv][c])) pv=r;
        if(fabs(M[pv][c])<1e-300) return 0; if(pv!=c) for(int j=0;j<=NA;j++){double t=M[c][j];M[c][j]=M[pv][j];M[pv][j]=t;}
        for(int r=c+1;r<NA;r++){ double f=M[r][c]/M[c][c]; for(int j=c;j<=NA;j++) M[r][j]-=f*M[c][j]; } }
    for(int i=NA-1;i>=0;i--){ double s=M[i][NA]; for(int j=i+1;j<NA;j++) s-=M[i][j]*x[j]; x[i]=s/M[i][i]; } return 1;
}
static double wrap2pi(double x){ x=fmod(x,2*M_PI); if(x<0) x+=2*M_PI; return x; }
static double cdist(double a,double b){ double d=fabs(a-b); return d>M_PI?2*M_PI-d:d; }
static int count_real_grid(const RParams *p, int n, double sols[][NA], int maxs){
    int ns=0, tot=1; for(int k=0;k<NA;k++) tot*=n;
    for(int idx=0; idx<tot; idx++){
        double th[NB]={0}; int r=idx; for(int k=0;k<NA;k++){ th[k+1]=2*M_PI*((r%n)+0.5)/n; r/=n; }
        double f[NA], J[NA][NA], dx[NA]; int ok=0;
        for(int it=0;it<80;it++){ reval(p,th,f,J); if(!rsolve(J,f,dx)) break;
            double nd=0; for(int k=0;k<NA;k++) nd+=fabs(dx[k]); double t=nd>1?1/nd:1;
            for(int k=0;k<NA;k++) th[k+1]-=t*dx[k]; if(nd<1e-13){ok=1;break;} }
        if(!ok) continue; reval(p,th,f,NULL); double res=0; for(int k=0;k<NA;k++) res+=fabs(f[k]); if(res>1e-9) continue;
        double x[NA]; for(int k=0;k<NA;k++) x[k]=wrap2pi(th[k+1]);
        int dup=0; for(int s=0;s<ns;s++){ double d=0; for(int k=0;k<NA;k++) d+=cdist(x[k],sols[s][k]); if(d<1e-7){dup=1;break;} }
        if(!dup && ns<maxs) memcpy(sols[ns++],x,sizeof x);
    }
    return ns;
}

// ---------------- complex homotopy ----------------
typedef struct { cx b[NB][NB]; cx P[NB]; } CParams;
static void Fc(const CParams *p, const cx z[NV], cx F[NV], cx J[NV][NV]){
    cx x[NB], y[NB]; x[0]=1; y[0]=1; for(int i=1;i<NB;i++){ x[i]=z[i-1]; y[i]=z[NA+i-1]; }
    if(J) memset(J,0,sizeof(cx)*NV*NV);
    for(int i=1;i<NB;i++){ cx s=-2*I*p->P[i];
        for(int j=0;j<NB;j++) if(j!=i){ cx b=p->b[i][j]; s+=b*(x[i]*y[j]-x[j]*y[i]);
            if(J){ J[i-1][i-1]+=b*y[j]; J[i-1][NA+i-1]+=-b*x[j]; if(j>=1){ J[i-1][j-1]+=-b*y[i]; J[i-1][NA+j-1]+=b*x[i]; } } }
        F[i-1]=s; F[NA+i-1]=x[i]*y[i]-1; if(J){ J[NA+i-1][i-1]=y[i]; J[NA+i-1][NA+i-1]=x[i]; } }
}
static int clsolve(cx A[NV][NV], const cx b[NV], cx x[NV]){
    cx M[NV][NV+1]; for(int i=0;i<NV;i++){ for(int j=0;j<NV;j++) M[i][j]=A[i][j]; M[i][NV]=b[i]; }
    for(int c=0;c<NV;c++){ int pv=c; double mx=cabs(M[c][c]); for(int r=c+1;r<NV;r++) if(cabs(M[r][c])>mx){mx=cabs(M[r][c]);pv=r;}
        if(mx<1e-300) return 0; if(pv!=c) for(int j=0;j<=NV;j++){cx t=M[c][j];M[c][j]=M[pv][j];M[pv][j]=t;}
        for(int r=c+1;r<NV;r++){ cx f=M[r][c]/M[c][c]; for(int j=c;j<=NV;j++) M[r][j]-=f*M[c][j]; } }
    for(int i=NV-1;i>=0;i--){ cx s=M[i][NV]; for(int j=i+1;j<NV;j++) s-=M[i][j]*x[j]; x[i]=s/M[i][i]; } return 1;
}
static double cnrm(const cx v[NV]){ double s=0; for(int k=0;k<NV;k++) s+=creal(v[k]*conj(v[k])); return sqrt(s); }
static void cmix(CParams *o,const CParams *a,const CParams *b,cx t){ for(int i=0;i<NB;i++){ o->P[i]=(1-t)*a->P[i]+t*b->P[i]; for(int j=0;j<NB;j++) o->b[i][j]=(1-t)*a->b[i][j]+t*b->b[i][j]; } }
static void cdiff(CParams *o,const CParams *a,const CParams *b){ for(int i=0;i<NB;i++){ o->P[i]=b->P[i]-a->P[i]; for(int j=0;j<NB;j++) o->b[i][j]=b->b[i][j]-a->b[i][j]; } }
static void tocp(CParams *c,const double *v){ memset(c,0,sizeof *c); for(int k=0;k<NE;k++) c->b[EI[k]][EJ[k]]=c->b[EJ[k]][EI[k]]=v[k]; for(int i=1;i<NB;i++) c->P[i]=v[NE+i-1]; }

static int ptrack(const CParams *a, const CParams *b, cx z[NV]){
    CParams d, pt; cdiff(&d,a,b); double t=0,h=0.05; int steps=0;
    cx F[NV],J[NV][NV],Ft[NV],dz[NV],zp[NV],r[NV];
    while(t<1 && steps<4000){ steps++; if(t+h>1) h=1-t;
        cmix(&pt,a,b,t); Fc(&pt,z,F,J); Fc(&d,z,Ft,NULL); for(int i=NA;i<NV;i++) Ft[i]=0;
        for(int k=0;k<NV;k++) r[k]=-Ft[k]; if(!clsolve(J,r,dz)) return 0;
        for(int k=0;k<NV;k++) zp[k]=z[k]+0.5*h*dz[k];
        cmix(&pt,a,b,t+0.5*h); Fc(&pt,zp,F,J); Fc(&d,zp,Ft,NULL); for(int i=NA;i<NV;i++) Ft[i]=0;
        for(int k=0;k<NV;k++) r[k]=-Ft[k]; if(!clsolve(J,r,dz)){ h*=0.5; continue; }
        for(int k=0;k<NV;k++) zp[k]=z[k]+h*dz[k];
        double nt=t+h; int ok=0; cmix(&pt,a,b,nt);
        for(int it=0;it<4;it++){ Fc(&pt,zp,F,J); if(!clsolve(J,F,dz)) break; for(int k=0;k<NV;k++) zp[k]-=dz[k];
            double rel=cnrm(dz)/(1+cnrm(zp)); if(rel<1e-10){ok=1;break;} if(it==0&&rel>0.05) break; }
        if(ok){ memcpy(z,zp,sizeof zp); t=nt; h=fmin(h*1.5,0.2);} else { h*=0.5; if(h<1e-11) return 0; }
    }
    if(t<1) return 0;
    for(int it=0;it<6;it++){ Fc(b,z,F,J); if(!clsolve(J,F,dz)) return 0; for(int k=0;k<NV;k++) z[k]-=dz[k]; if(cnrm(dz)<1e-14*(1+cnrm(z))) break; }
    Fc(b,z,F,NULL); return cnrm(F)<1e-8*(1+cnrm(z));
}

#define NMAX 70
static CParams P0; static cx S0[NMAX][NV]; static int NS0=0;
static const cx GAM = 0.6234898 + 0.7818315*I;
static int ph_init(unsigned seed){
    edges_init(); srand(seed);
    for(int tries=0;tries<10;tries++){
        memset(&P0,0,sizeof P0);
        for(int i=0;i<NB;i++) for(int j=i+1;j<NB;j++){ cx v=(rand()/(double)RAND_MAX-0.5)+I*(rand()/(double)RAND_MAX-0.5); P0.b[i][j]=P0.b[j][i]=v; }
        for(int i=1;i<NB;i++) P0.P[i]=(rand()/(double)RAND_MAX-0.5)+I*(rand()/(double)RAND_MAX-0.5);
        NS0=0;
        for(int m=0;m<(1<<NV);m++){
            cx z[NV]; for(int k=0;k<NV;k++) z[k]=(m>>k)&1?-1:1;
            double t=0,h=0.02; int st=0, good=1; cx H[NV],Hz[NV][NV],Ht[NV],dz[NV],zp[NV],r[NV],F[NV],JF[NV][NV];
            #define HS(zz,tt) do{ Fc(&P0,zz,F,JF); for(int k=0;k<NV;k++){cx G=zz[k]*zz[k]-1; H[k]=(1-(tt))*GAM*G+(tt)*F[k]; Ht[k]=F[k]-GAM*G; for(int j=0;j<NV;j++) Hz[k][j]=(tt)*JF[k][j]+(j==k?(1-(tt))*GAM*2*zz[k]:0);} }while(0)
            while(t<1&&st<8000){ st++; if(t+h>1)h=1-t;
                HS(z,t); for(int k=0;k<NV;k++) r[k]=-Ht[k]; if(!clsolve(Hz,r,dz)){good=0;break;}
                for(int k=0;k<NV;k++) zp[k]=z[k]+0.5*h*dz[k];
                HS(zp,t+0.5*h); for(int k=0;k<NV;k++) r[k]=-Ht[k]; if(!clsolve(Hz,r,dz)){h*=0.5;continue;}
                for(int k=0;k<NV;k++) zp[k]=z[k]+h*dz[k];
                double nt=t+h; int ok=0;
                for(int it=0;it<4;it++){ HS(zp,nt); if(!clsolve(Hz,H,dz)) break; for(int k=0;k<NV;k++) zp[k]-=dz[k];
                    double rel=cnrm(dz)/(1+cnrm(zp)); if(rel<1e-10){ok=1;break;} if(it==0&&rel>0.1) break; }
                if(ok){memcpy(z,zp,sizeof zp);t=nt;h=fmin(h*1.6,0.1);} else {h*=0.5; if(h<1e-13){good=0;break;}}
                if(cnrm(z)>1e7){good=0;break;} }
            if(!good||t<1) continue;
            for(int it=0;it<8;it++){ Fc(&P0,z,F,JF); if(!clsolve(JF,F,dz)) break; for(int k=0;k<NV;k++) z[k]-=dz[k]; }
            Fc(&P0,z,F,NULL); if(cnrm(F)>1e-9*(1+cnrm(z))||cnrm(z)>1e6) continue;
            int dup=0; for(int s=0;s<NS0;s++){ cx d[NV]; for(int k=0;k<NV;k++) d[k]=z[k]-S0[s][k]; if(cnrm(d)<1e-6){dup=1;break;} }
            if(!dup && NS0<NMAX) memcpy(S0[NS0++],z,sizeof z);
        }
        if(NS0==NMAX) return NS0;
    }
    return NS0;
}
static double defect(const cx z[NV]){ double d=0; for(int i=0;i<NA;i++){ double a=fabs(log(cabs(z[i]))); if(a>d) d=a; } return d; }
// track all start solutions to real params v; returns #converged, real count, sum of defects of non-real
static int ph_solve(const double *v, int *nreal, double *dsum, cx out[][NV]){
    CParams tgt; tocp(&tgt,v); int nc=0, R=0; double ds=0;
    for(int s=0;s<NS0;s++){ cx z[NV]; memcpy(z,S0[s],sizeof z); if(!ptrack(&P0,&tgt,z)) continue;
        if(out) memcpy(out[nc],z,sizeof z); nc++; double d=defect(z); if(d<1e-7) R++; else ds+=d; }
    *nreal=R; *dsum=ds; return nc;
}
