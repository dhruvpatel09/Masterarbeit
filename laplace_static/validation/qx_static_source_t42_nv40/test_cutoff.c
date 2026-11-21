/* Reuse the pilot's independent quadratic sum and deterministic endpoint data. */
#define main full_matrix_test_main
#include "mixed_contractions.c"
#undef main
#include "source_time_plan.h"
#include "matrix_plan.h"

int main(void) {
    const int full[] = {40,60,80,100};
    assert(MATRIX_NRADII==2 && MATRIX_MAX_R==12 && MATRIX_RECORDS==136);
    assert(matrix_radii[0]==4 && matrix_radii[1]==12 && matrix_cutoffs[0]==40);
    for (int cfg=100;cfg<=800;cfg+=10) {
        for (int t=0;t<192;t++) {
            int planned=(cfg!=100 && cfg!=640 && cfg!=650 && t==42);
            assert(source_time_scan_allowed(cfg,10,t)==planned);
            assert(!source_time_scan_allowed(cfg,40,t));
        }
    }
    for (int i=0;i<10;i++) {
        endpoint_packet x,y;
        qcd_complex_16 focused[4][4], prior[4][4];
        fill(&x);
        fill(&y);
        assert(!packet_mixed_all(&x,&y,full,4,prior));
        assert(!packet_mixed_all(&x,&y,matrix_cutoffs,1,focused));
        close_value(focused[0][0],prior[0][0]);
        close_value(focused[0][0],brute(&x,&y,40,40));
    }
    return 0;
}
