#include <stdio.h>
#include "pfn.h"
// complex solution count for K5 subgraphs: track the 70 generic solutions to random complex params with masked edges
int main(){ ph_init(3);
  // edge order (0,1)(0,2)(0,3)(0,4)(1,2)(1,3)(1,4)(2,3)(2,4)(3,4)
  const char *names[]={"K5","K5 minus 1 edge","K5 minus 2 adjacent","K5 minus 2 disjoint (wheel W4)","K5 minus triangle","K5 minus path of 3","K5 minus star of 3","K5 minus 3-matching? (path+edge)"};
  const char *masks[]={"1111111111","1111111110","1111111100","1111110110","1111101100","1111110100","1110110110","1111011010"};
  srand(11);
  for(int g=0;g<8;g++){ CParams t; memset(&t,0,sizeof t);
    for(int k=0;k<NE;k++) if(masks[g][k]=='1'){ cx v=(rand()/(double)RAND_MAX-0.5)+I*(rand()/(double)RAND_MAX-0.5); t.b[EI[k]][EJ[k]]=t.b[EJ[k]][EI[k]]=v; }
    for(int i=1;i<NB;i++) t.P[i]=(rand()/(double)RAND_MAX-0.5)+I*(rand()/(double)RAND_MAX-0.5);
    int nc=0; static cx sols[NMAX][NV];
    for(int s=0;s<NS0;s++){ cx z[NV]; memcpy(z,S0[s],sizeof z); if(!ptrack(&P0,&t,z)) continue; if(cnrm(z)>1e5) continue;
      int dup=0; for(int r=0;r<nc;r++){ cx d[NV]; for(int k=0;k<NV;k++) d[k]=z[k]-sols[r][k]; if(cnrm(d)<1e-6){dup=1;break;} } if(!dup) memcpy(sols[nc++],z,sizeof z); }
    printf("%-36s mask %s : %d complex solutions\n",names[g],masks[g],nc); }
}
