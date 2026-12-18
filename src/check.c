#include <stdio.h>
#include "lib/pf4.h"
// usage: check b01 b02 b03 b12 b13 b23 [P1 P2 P3] [grid]
int main(int argc, char **argv) {
    Params p; double v[6]; memset(&p, 0, sizeof p);
    for (int k = 0; k < 6; k++) v[k] = atof(argv[1+k]);
    set_b(&p, v);
    for (int k = 0; k < 3 && argc > 7+k; k++) p.P[k+1] = atof(argv[7+k]);
    int n = argc > 10 ? atoi(argv[10]) : 24;
    double sols[64][3], md;
    int c = count_real(&p, n, sols, 64, &md);
    printf("real solutions: %d  (min |det J| = %.3g)\n", c, md);
    for (int s = 0; s < c; s++) printf("  %.10f %.10f %.10f\n", sols[s][0], sols[s][1], sols[s][2]);
    return 0;
}
