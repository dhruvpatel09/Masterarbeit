#include "clover_trace.h"

enum { MIDPOINT_T = MATRIX_T0 + FIXED_TAU/2, HALF_PLANE = 4, PLANE_SIDE = 2*HALF_PLANE + 1 };
enum { E2, B2,
#ifdef QX_MEASURE_TRACE
       E2_TRACE, B2_TRACE,
#endif
       N_DENSITIES };
enum { VACUUM, PRODUCT_RE, PRODUCT_IM, N_PRIMARIES };
static double density[NS*NS*NS][N_DENSITIES];
typedef double midpoint_sums[PLANE_SIDE][PLANE_SIDE][N_DENSITIES][N_PRIMARIES];

static int spatial_index(int x, int y, int z)
{
    return x + NS*(y + NS*z);
}

static int midpoint_index(const int origin[3], int axis, int du, int dv)
{
    int position[3] = {origin[0], origin[1], origin[2]};
    position[axis] += FIXED_R/2;
    position[(axis + 1)%3] += du;
    position[(axis + 2)%3] += dv;
    for (int i=0; i<3; ++i) position[i] = (position[i] + NS)%NS;
    return spatial_index(position[0], position[1], position[2]);
}

/* Use the original field for the probe and release the clover field before HYP. */
static void prepare_midpoint(qcd_gaugeField *original)
{
    qcd_geometry *g = original->geo;
    qcd_cloverField clover;
    fail(qcd_initCloverField(&clover, g), "clover allocation");
    fail(qcd_calculateCloverField(&clover, original), "clover construction");
    fail(FIXED_R%2 || FIXED_TAU%2 || g->lL[0] != NT, "midpoint geometry");

    double local_error = 0., max_error;
    int bad = 0;
    for (int x=0; x<g->lL[1]; ++x) for (int y=0; y<g->lL[2]; ++y) for (int z=0; z<g->lL[3]; ++z) {
        long v = qcd_LEXIC(MIDPOINT_T, x, y, z, g->lL);
        int location = spatial_index(x+g->Pos[1]*g->lL[1], y+g->Pos[2]*g->lL[2], z+g->Pos[3]*g->lL[3]);
        /* qcdlib planes 01, 02, 03 are electric; 12, 13, 23 are magnetic. */
        for (int plane=0; plane<6; ++plane) {
            double re[3][3], im[3][3];
            for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
                re[i][j] = clover.D[v][plane][i][j].re;
                im[i][j] = clover.D[v][plane][i][j].im;
            }
            qx_clover_components part = qx_clover_plane(re, im);
            double identity = fabs(part.raw - part.trace_component - part.traceless_direct);
            if (!isfinite(identity) || identity > 1e-12*fmax(1., part.raw)
                    || !isfinite(part.traceless_direct) || part.traceless_direct < 0.) bad = 1;
            local_error = fmax(local_error, identity);
            density[location][plane < 3 ? E2 : B2] += part.traceless_direct;
#ifdef QX_MEASURE_TRACE
            density[location][plane < 3 ? E2_TRACE : B2_TRACE] += part.trace_component;
#endif
        }
    }
    qcd_destroyCloverField(&clover);
    fail(bad, "invalid clover trace identity");
    unsigned long long local_count = (unsigned long long)g->lV3, count;
    MPI_Allreduce(&local_count, &count, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    fail(count != NS*NS*NS, "midpoint slice volume");
    MPI_Allreduce(MPI_IN_PLACE, density, NS*NS*NS*N_DENSITIES, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Reduce(&local_error, &max_error, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    if (!myid) {
        double mean[N_DENSITIES] = {0.}, correction[N_DENSITIES] = {0.};
        for (int site=0; site<NS*NS*NS; ++site) for (int d=0; d<N_DENSITIES; ++d)
            kahan_add(density[site][d], &mean[d], &correction[d]);
        printf("MIDPOINT_DENSITY cfg=%d t=%d Nsite=%llu E2=%.17e B2=%.17e identity_max=%.17e",
               cfg, MIDPOINT_T, count, mean[E2]/count, mean[B2]/count, max_error);
#ifdef QX_MEASURE_TRACE
        printf(" E2_TRACE=%.17e B2_TRACE=%.17e", mean[E2_TRACE]/count, mean[B2_TRACE]/count);
#endif
        putchar('\n');
    }
}

static void accumulate_midpoint(midpoint_sums sums, midpoint_sums corrections,
                                const int origin[3], int axis, qcd_complex_16 loop)
{
    for (int i=0; i<PLANE_SIDE; ++i) for (int j=0; j<PLANE_SIDE; ++j) {
        int z = midpoint_index(origin, axis, i-HALF_PLANE, j-HALF_PLANE);
        for (int d=0; d<N_DENSITIES; ++d) {
            double vac = density[z][d];
            double primaries[N_PRIMARIES] = {vac, loop.re*vac, loop.im*vac};
            for (int p=0; p<N_PRIMARIES; ++p)
                kahan_add(primaries[p], &sums[i][j][d][p], &corrections[i][j][d][p]);
        }
    }
}

static void emit_midpoint(int axis, const midpoint_sums local, unsigned long long count)
{
    midpoint_sums global;
    MPI_Reduce(local, global, PLANE_SIDE*PLANE_SIDE*N_DENSITIES*N_PRIMARIES, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if (myid) return;
    for (int i=0; i<PLANE_SIDE; ++i) for (int j=0; j<PLANE_SIDE; ++j) {
        double (*value)[N_PRIMARIES] = global[i][j];
        printf("MIDPOINT_PROBE cfg=%d t=%d axis=%d du=%d dv=%d Nsrc=%llu"
               " E2=%.17e LE2_RE=%.17e LE2_IM=%.17e B2=%.17e LB2_RE=%.17e LB2_IM=%.17e",
               cfg, MIDPOINT_T, axis, i-HALF_PLANE, j-HALF_PLANE, count,
               value[E2][VACUUM]/count, value[E2][PRODUCT_RE]/count, value[E2][PRODUCT_IM]/count,
               value[B2][VACUUM]/count, value[B2][PRODUCT_RE]/count, value[B2][PRODUCT_IM]/count);
#ifdef QX_MEASURE_TRACE
        printf(" E2_TRACE=%.17e LE2_TRACE_RE=%.17e LE2_TRACE_IM=%.17e"
               " B2_TRACE=%.17e LB2_TRACE_RE=%.17e LB2_TRACE_IM=%.17e",
               value[E2_TRACE][VACUUM]/count, value[E2_TRACE][PRODUCT_RE]/count,
               value[E2_TRACE][PRODUCT_IM]/count, value[B2_TRACE][VACUUM]/count,
               value[B2_TRACE][PRODUCT_RE]/count, value[B2_TRACE][PRODUCT_IM]/count);
#endif
        putchar('\n');
    }
}
