#include <stdio.h>
#include "pfn.h"
int main(int argc,char**argv){ edges_init(); double v[NP]; for(int k=0;k<NP;k++) v[k]=atof(argv[1+k]); int n=atoi(argv[1+NP]);
  RParams p; rset(&p,v); static double sl[200][NA]; int R=count_real_grid(&p,n,sl,200);
  fprintf(stderr,"newton grid %d^4: %d real\n",n,R); for(int s=0;s<R;s++){ for(int k=0;k<NA;k++) printf("%.15f ",sl[s][k]); printf("\n"); } }
