// Parameter homotopy with complex parameters. Reuses lsolve/nrm from hc.h.
#include "hc.h"
typedef struct { cx b[4][4]; cx P[4]; } CParams;

static void Fc(const CParams *p, const cx z[NV], cx F[NV], cx J[NV][NV]) {
    cx x[4] = {1, z[0], z[1], z[2]}, y[4] = {1, z[3], z[4], z[5]};
    if (J) memset(J, 0, sizeof(cx)*NV*NV);
    for (int i = 1; i <= 3; i++) {
        cx s = -2*I*p->P[i];
        for (int j = 0; j < 4; j++) if (j != i) {
            cx b = p->b[i][j];
            s += b*(x[i]*y[j] - x[j]*y[i]);
            if (J) { J[i-1][i-1] += b*y[j]; J[i-1][3+i-1] += -b*x[j];
                     if (j >= 1) { J[i-1][j-1] += -b*y[i]; J[i-1][3+j-1] += b*x[i]; } }
        }
        F[i-1] = s; F[3+i-1] = x[i]*y[i] - 1;
        if (J) { J[3+i-1][i-1] = y[i]; J[3+i-1][3+i-1] = x[i]; }
    }
}
static void cmix(CParams *o, const CParams *a, const CParams *b, cx t) {
    for (int i=0;i<4;i++){ o->P[i]=(1-t)*a->P[i]+t*b->P[i]; for(int j=0;j<4;j++) o->b[i][j]=(1-t)*a->b[i][j]+t*b->b[i][j]; }
}
static void cdiff(CParams *o, const CParams *a, const CParams *b) { // o = b - a
    for (int i=0;i<4;i++){ o->P[i]=b->P[i]-a->P[i]; for(int j=0;j<4;j++) o->b[i][j]=b->b[i][j]-a->b[i][j]; }
}
static void tocp(CParams *c, const double v[9]) {
    int I1[6]={0,0,0,1,1,2}, J1[6]={1,2,3,2,3,3}; memset(c,0,sizeof *c);
    for (int k=0;k<6;k++) c->b[I1[k]][J1[k]] = c->b[J1[k]][I1[k]] = v[k];
    for (int k=0;k<3;k++) c->P[k+1] = v[6+k];
}

// Track z from params a (t=0) to b (t=1) along straight line in parameter space.
static int ptrack(const CParams *a, const CParams *b, cx z[NV]) {
    CParams d, pt; cdiff(&d, a, b);
    double t = 0, h = 0.05; int steps = 0;
    cx F[NV], J[NV][NV], Ft[NV], dz[NV], zp[NV], r[NV];
    while (t < 1 && steps < 3000) {
        steps++; if (t+h > 1) h = 1-t;
        cmix(&pt, a, b, t); Fc(&pt, z, F, J);
        // F_t = F(z; d) without constant terms: linear in params, so F(z;d) minus the "-1" rows
        Fc(&d, z, Ft, NULL); for (int i=3;i<6;i++) Ft[i] = 0;
        for(int k=0;k<NV;k++) r[k]=-Ft[k];
        if (!lsolve(J, r, dz)) return 0;
        for (int k=0;k<NV;k++) zp[k] = z[k] + 0.5*h*dz[k];
        cmix(&pt, a, b, t+0.5*h); Fc(&pt, zp, F, J); Fc(&d, zp, Ft, NULL); for (int i=3;i<6;i++) Ft[i]=0;
        for(int k=0;k<NV;k++) r[k]=-Ft[k];
        if (!lsolve(J, r, dz)) { h*=0.5; continue; }
        for (int k=0;k<NV;k++) zp[k] = z[k] + h*dz[k];
        double nt = t+h; int ok = 0;
        cmix(&pt, a, b, nt);
        for (int it=0; it<4; it++) {
            Fc(&pt, zp, F, J); if (!lsolve(J, F, dz)) break;
            for (int k=0;k<NV;k++) zp[k] -= dz[k];
            double rel = nrm(dz)/(1+nrm(zp));
            if (rel < 1e-10) { ok = 1; break; }
            if (it==0 && rel > 0.05) break;
        }
        if (ok) { memcpy(z,zp,sizeof zp); t = nt; h = fmin(h*1.5, 0.2); }
        else { h *= 0.5; if (h < 1e-10) return 0; }
    }
    if (t < 1) return 0;
    for (int it=0; it<6; it++){ Fc(b, z, F, J); if(!lsolve(J,F,dz)) return 0; for(int k=0;k<NV;k++) z[k]-=dz[k]; if(nrm(dz)<1e-14*(1+nrm(z))) break; }
    Fc(b, z, F, NULL); return nrm(F) < 1e-8*(1+nrm(z));
}

static CParams P0; static cx S0[20][NV]; static int ready = 0;

static int ph_init(unsigned long long seed) {
    // random complex params, solve by total degree
    srand(seed);
    for (int tries=0; tries<10; tries++) {
        memset(&P0,0,sizeof P0);
        for (int i=0;i<4;i++) for(int j=i+1;j<4;j++){ cx v = (rand()/(double)RAND_MAX-0.5) + I*(rand()/(double)RAND_MAX-0.5); P0.b[i][j]=P0.b[j][i]=v; }
        for (int i=1;i<4;i++) P0.P[i] = (rand()/(double)RAND_MAX-0.5) + I*(rand()/(double)RAND_MAX-0.5);
        // total degree with complex params: reuse track() by a quick adapter
        int ns = 0;
        for (int m=0;m<64;m++){
            cx z[NV]; for(int k=0;k<NV;k++) z[k]=(m>>k)&1?-1:1;
            // homotopy from G to F(P0): track via ptrack-like loop using hc's Hsys needs real params; do it manually
            double t=0,h=0.02; int st=0, good=1; cx H[NV],Hz[NV][NV],Ht[NV],dz[NV],zp[NV],r[NV];
            while (t<1 && st<5000){ st++; if(t+h>1)h=1-t;
                cx F[NV],JF[NV][NV];
                #define HS(zz,tt) do{ Fc(&P0,zz,F,JF); for(int k=0;k<NV;k++){cx G=zz[k]*zz[k]-1; H[k]=(1-(tt))*GAMMA*G+(tt)*F[k]; Ht[k]=F[k]-GAMMA*G; for(int j=0;j<NV;j++) Hz[k][j]=(tt)*JF[k][j]+(j==k?(1-(tt))*GAMMA*2*zz[k]:0);} }while(0)
                HS(z,t); for(int k=0;k<NV;k++) r[k]=-Ht[k]; if(!lsolve(Hz,r,dz)){good=0;break;}
                for(int k=0;k<NV;k++) zp[k]=z[k]+0.5*h*dz[k];
                HS(zp,t+0.5*h); for(int k=0;k<NV;k++) r[k]=-Ht[k]; if(!lsolve(Hz,r,dz)){h*=0.5;continue;}
                for(int k=0;k<NV;k++) zp[k]=z[k]+h*dz[k];
                double nt=t+h; int ok=0;
                for(int it=0;it<4;it++){ HS(zp,nt); if(!lsolve(Hz,H,dz)) break; for(int k=0;k<NV;k++) zp[k]-=dz[k];
                    double rel=nrm(dz)/(1+nrm(zp)); if(rel<1e-10){ok=1;break;} if(it==0&&rel>0.1)break; }
                if(ok){memcpy(z,zp,sizeof zp);t=nt;h=fmin(h*1.6,0.1);} else {h*=0.5; if(h<1e-13){good=0;break;}}
                if(nrm(z)>1e7){good=0;break;}
            }
            if(!good||t<1) continue;
            cx F[NV],JF[NV][NV]; for(int it=0;it<8;it++){Fc(&P0,z,F,JF); if(!lsolve(JF,F,dz)) break; for(int k=0;k<NV;k++) z[k]-=dz[k];}
            Fc(&P0,z,F,NULL); if(nrm(F)>1e-9*(1+nrm(z))||nrm(z)>1e6) continue;
            int dup=0; for(int s=0;s<ns;s++){cx d[NV]; for(int k=0;k<NV;k++) d[k]=z[k]-S0[s][k]; if(nrm(d)<1e-6){dup=1;break;}}
            if(!dup && ns<20) memcpy(S0[ns++],z,sizeof z);
        }
        if (ns == 20) { ready = 1; return 20; }
    }
    return 0;
}

// Solve at real parameters v: tracks the 20 start solutions. Returns #converged; outputs real count & min defect of nonreal.
static int ph_solve(const double v[9], int *nreal, double *mindef, cx out[20][NV]) {
    CParams tgt; tocp(&tgt, v);
    int nc = 0, R = 0; double md = 1e300;
    for (int s=0;s<20;s++){
        cx z[NV]; memcpy(z, S0[s], sizeof z);
        if (!ptrack(&P0, &tgt, z)) continue;
        if (out) memcpy(out[nc], z, sizeof z);
        nc++;
        double d = defect(z);
        if (d < 1e-7) R++; else if (d < md) md = d;
    }
    *nreal = R; *mindef = md; return nc;
}
