#include <stdio.h>
#include "../lib/ph.h"
int main(){ ph_init(5); double es[]={0.1,-0.1,-0.3};
 for(int q=0;q<3;q++){ double e=es[q]; double v[9]={2,1+e,1,1,2,1+e,0,0,0}; int R; double d; int nc=ph_solve(v,&R,&d,NULL);
  printf("e=%+.2f: homotopy finds %d complex, %d real\n",e,nc,R);} }
