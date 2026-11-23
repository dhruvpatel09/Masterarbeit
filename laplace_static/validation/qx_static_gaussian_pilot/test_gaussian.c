/* Deterministic endpoint packets, color rotations and legacy diagonals. */
#define main hard_cutoff_tests_main
#include "mixed_contractions.c"
#undef main
#include "gaussian.h"

int main(void)
{
    endpoint_packet x,y;
    slice_weights src,snk;
    profile_values fast,direct,changed;
    double check[profiles];
    mode_weights(.014,check);
    assert(fabs(check[0]-exp(-.5))<1e-14 && check[flat]==1.);
    for (int n=0;n<NV;++n) {
        mode_weights(.016+n*.00028,src[n]);
        mode_weights(.019+n*.00025,snk[n]);
    }
    fill(&x);
    fill(&y);
    gaussian_values(&x,&y,src,snk,fast);
    gaussian_direct(&x,&y,src,snk,direct);
    for (int c=0;c<truncations;++c) {
        active_modes=retained[c];
        close_value(fast[c][pairs-1],packet_pair(&x,&y));
        for (int p=0;p<pairs;++p) close_value(fast[c][p],direct[c][p]);
    }
    gauge_change(&x,.27);
    gauge_change(&y,.51);
    gaussian_values(&x,&y,src,snk,changed);
    for (int c=0;c<truncations;++c)
        for (int p=0;p<pairs;++p) close_value(fast[c][p],changed[c][p]);

    /* Only (source mode 2, sink mode 64) contributes. The independent
       closed-form answer distinguishes orientation, slicing and the two cutoffs. */
    memset(&x,0,sizeof(x));
    for (int d=0;d<3;++d) x.p[d][d].re=1.;
    x.v[0][1][0].re=1.;
    x.v[1][63][0].re=2.;
    gaussian_values(&x,&x,src,snk,fast);
    for (int p=0;p<pairs;++p) {
        double expected = 4.*src[1][src_of(p)]*snk[63][snk_of(p)];
        assert(fast[0][p].re==0. && fast[0][p].im==0.);
        close_value(fast[1][p],((qcd_complex_16){expected,0.}));
    }
    assert(fast[1][3].re>1e3*fast[1][12].re);
    puts("PASS Gaussian weights, all ordered double sums, cutoff controls, gauge rotations and endpoint orientation");
    return 0;
}
