#include <stdio.h>
#include "../lib/ph.h"
// (A) is deg_inf(s) a function of the signs of c(A,B) = sum_{i in A, j in B} c_ij over all disjoint nonempty A,B?
// (B) Descartes test: sextic whose roots are u = 1 - X_ij^2 over the 6 nonflat X's; map (0,1) -> (0,inf) by w=u/(1-u);
//     count sign changes of the w-polynomial. a=6 needs 6 sign changes for EVERY edge choice.
static unsigned long long rs = 8675309ULL;
static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static double nrand(){ double u=urand()+1e-300,v=urand(); return sqrt(-2*log(u))*cos(2*M_PI*v); }
static double det3(double J[3][3]){ return J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]); }
static int EI[6]={0,0,0,1,1,2}, EJ[6]={1,2,3,2,3,3};
static double hessdet(double c[4][4], double ph[4], int hyper){
    double H[3][3]={{0}};
    for(int i=1;i<4;i++) for(int j=0;j<4;j++) if(j!=i){ double w=c[i][j]*(hyper?cosh(ph[i]-ph[j]):cos(ph[i]-ph[j]));
        H[i-1][i-1]+=w; if(j>=1) H[i-1][j-1]-=w; }
    return det3(H);
}
static signed char *tab; static unsigned char *seen;
int main(int argc,char**argv){
    int T=atoi(argv[1]); ph_init(23);
    int pairs[40][2], np=0;   // disjoint nonempty A,B as bitmasks, unordered
    for(int A=1;A<16;A++) for(int B=A+1;B<16;B++) if(!(A&B)) { pairs[np][0]=A; pairs[np][1]=B; np++; }
    tab=calloc(1u<<np,1); seen=calloc(1u<<np,1);
    long conflicts=0, obs=0, keys=0; int maxsc[6]={0}; long sc6=0, scdist[7]={0};
    for(int t=0;t<T;t++){
        double v[9]; for(int k=0;k<6;k++) v[k]=nrand()*(urand()<0.3?4:1); v[6]=v[7]=v[8]=0;
        cx S[20][NV]; int R; double md; if(ph_solve(v,&R,&md,S)!=20) continue;
        double b[4][4]={{0}}; for(int k=0;k<6;k++) b[EI[k]][EJ[k]]=b[EJ[k]][EI[k]]=v[k];
        int sec[8]={0}; cx Xs[12][4][4]; int nX=0;
        for(int q=0;q<20;q++){
            cx x[4]={1,S[q][0],S[q][1],S[q][2]}, y[4]={1,S[q][3],S[q][4],S[q][5]};
            int unit=1, realx=1; for(int i=1;i<4;i++){ if(fabs(cabs(x[i])-1)>1e-7) unit=0; if(fabs(cimag(x[i]))>1e-7*cabs(x[i])) realx=0; }
            if(unit&&realx) continue;
            for(int i=0;i<4;i++)for(int j=0;j<4;j++) Xs[nX][i][j]=(x[i]*y[j]+x[j]*y[i])/2; nX++;
            if(!unit && realx){ int m=0; double phi[4]={0}; double c[4][4];
                for(int i=1;i<4;i++){ if(creal(x[i])<0) m|=1<<(i-1); phi[i]=-log(fabs(creal(x[i]))); }
                int s[4]={1,(m&1)?-1:1,(m&2)?-1:1,(m&4)?-1:1};
                for(int i=0;i<4;i++)for(int j=0;j<4;j++) c[i][j]=b[i][j]*s[i]*s[j];
                sec[m] += hessdet(c,phi,1)>0?1:-1; }
        }
        for(int m=0;m<8;m++){
            int s[4]={1,(m&1)?-1:1,(m&2)?-1:1,(m&4)?-1:1}; double c[4][4], z[4]={0};
            for(int i=0;i<4;i++)for(int j=0;j<4;j++) c[i][j]=b[i][j]*s[i]*s[j];
            int deg=(hessdet(c,z,1)>0?1:-1)+sec[m];
            unsigned key=0;
            for(int p=0;p<np;p++){ double w=0; for(int i=0;i<4;i++) if(pairs[p][0]>>i&1) for(int j=0;j<4;j++) if(pairs[p][1]>>j&1) w+=c[i][j]; if(w<0) key|=1u<<p; }
            obs++; if(!seen[key]){ seen[key]=1; tab[key]=deg; keys++; } else if(tab[key]!=deg) conflicts++;
        }
        // (B): 12 nonflat solutions -> 6 distinct X (pairs share X). take every other by dedupe
        cx U[6]; int nu;
        int mins=7;
        for(int e=0;e<6;e++){
            nu=0; cx used[12]; int nused=0;
            for(int q=0;q<nX;q++){ cx val=Xs[q][EI[e]][EJ[e]]; int d=0; for(int r=0;r<nused;r++) if(cabs(used[r]-val)<1e-8){d=1; used[r]=1e300; break;} // pair partner
                if(!d){ used[nused++]=val; } }
            // after pairing, entries not consumed are first-of-pair; rebuild: collect distinct by pairing count
            nu=0; for(int q=0;q<nX && nu<6;q++){ cx val=Xs[q][EI[e]][EJ[e]]; int dup=0; for(int r=0;r<nu;r++) if(cabs((1-U[r])-val*val)<1e-8){dup=1;break;} if(!dup) U[nu++]=1-val*val; }
            if(nu!=6) { mins=-1; break; }
            // poly in w: u = w/(1+w); prod (u - U_k) * (1+w)^6 = prod (w - U_k(1+w)) = prod ((1-U_k) w - U_k)
            cx pc[7]={1}; int deg=0;
            for(int k=0;k<6;k++){ cx a=1-U[k], bb=-U[k]; cx nwc[7]={0}; for(int d=0;d<=deg;d++){ nwc[d+1]+=pc[d]*a; nwc[d]+=pc[d]*bb; } deg++; memcpy(pc,nwc,sizeof pc); }
            double mx=0; for(int d=0;d<7;d++) mx=fmax(mx,cabs(pc[d]));
            int sc=0, last=0; for(int d=0;d<7;d++){ double r=creal(pc[d]); if(fabs(r)<1e-12*mx) continue; int sg=r>0?1:-1; if(last && sg!=last) sc++; last=sg; }
            if(sc<mins) mins=sc;
        }
        if(mins>=0){ scdist[mins]++; if(mins==6) sc6++; }
    }
    printf("(A) observations %ld, distinct sign-keys %ld, conflicts %ld\n", obs, keys, conflicts);
    printf("(B) min over the 6 edge choices of Descartes sign changes:"); for(int k=0;k<7;k++) printf(" %d:%ld",k,scdist[k]); printf("\n");
}
