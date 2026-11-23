/* The parent scan supplies the audited mode reader, HYP transport, endpoint
   packets and MPI shifts. Each weight table row has physical t and stored i. */
#include "gaussian.h"
#define GAUSSIAN_ROWS ((MATRIX_TMAX+1)*4*4*truncations*pairs)
static slice_weights weights[MATRIX_TMAX+1];

static void load_weights(const char *path)
{
    FILE *file = fopen(path, "r");
    fail(file == NULL, "open audited eigenvalue table");
    int bad = 0;
    for (int tau=0; tau<=MATRIX_TMAX; ++tau) {
        double previous = 0.;
        for (int n=0; n<NV; ++n) {
            int nc, t, i;
            double lambda;
            if (fscanf(file, "%d %d %d %lf", &nc, &t, &i, &lambda) != 4 ||
                nc != cfg || t != MATRIX_T0+tau || i != n ||
                !isfinite(lambda) || lambda<=0 || lambda>12.+1e-8 || lambda+1e-12<previous) {
                bad = 1;
                break;
            }
            mode_weights(lambda, weights[tau][n]);
            previous = lambda;
        }
        if (bad) break;
    }
    char extra;
    if (fscanf(file, " %c", &extra) != EOF || ferror(file)) bad = 1;
    fclose(file);
    fail(bad, "audited eigenvalue table identity, order or coverage");
}

typedef double profile_sums[truncations][pairs][2];

static void emit_profiles(int tau, int r, int axis, const profile_sums sums,
                          unsigned long long count)
{
    if (myid) return;
    for (int c=0; c<truncations; ++c) for (int p=0; p<pairs; ++p) {
        printf("PROFILE cfg=%d t0=%d t1=%d tau=%d R=%d axis=%d Nv=%d src=%s sink=%s Nsrc=%llu re=%.17e im=%.17e\n",
               cfg,MATRIX_T0,MATRIX_T0+tau,tau,r,axis,retained[c],names[src_of(p)],names[snk_of(p)],
               count,sums[c][p][0]/count,sums[c][p][1]/count);
        ++records;
    }
}

static void check_site(const endpoint_packet *x, const endpoint_packet *y,
                       int tau, int r, int axis, long site)
{
    profile_values fast, direct;
    gaussian_values(x,y,weights[0],weights[tau],fast);
    gaussian_direct(x,y,weights[0],weights[tau],direct);
    double worst = 0.;
    for (int c=0; c<truncations; ++c) for (int p=0; p<pairs; ++p) {
        qcd_complex_16 a = fast[c][p], b = direct[c][p];
        double tolerance = 1e-20 + 5e-12 * fmax(hypot(a.re,a.im),hypot(b.re,b.im));
        double ratio = hypot(a.re-b.re,a.im-b.im)/tolerance;
        if (!isfinite(ratio) || ratio > 1.) {
            fprintf(stderr,"Direct sum failed tau=%d R=%d axis=%d site=%ld Nv=%d %s/%s ratio=%.17g\n",
                    tau,r,axis,site,retained[c],names[src_of(p)],names[snk_of(p)],ratio);
            MPI_Abort(MPI_COMM_WORLD,1);
        }
        worst = fmax(worst,ratio);
    }
    printf("PROFILE_DIRECT tau=%d R=%d axis=%d site=%ld entries=%d max_error_over_tolerance=%.17e\n",
           tau,r,axis,site,truncations*pairs,worst);
}

static void measure_radius(const endpoint_packet *base, const endpoint_packet *shifted,
                           long volume, int tau, int r, int axis, profile_sums combined)
{
    profile_sums local = {0}, correction = {0}, global;
    for (long x=0; x<volume; ++x) {
        profile_values values;
        gaussian_values(&base[x],&shifted[x],weights[0],weights[tau],values);
        for (int c=0; c<truncations; ++c) for (int p=0; p<pairs; ++p) {
            kahan_add(values[c][p].re,&local[c][p][0],&correction[c][p][0]);
            kahan_add(values[c][p].im,&local[c][p][1],&correction[c][p][1]);
        }
    }
    if (!myid && matrix_contains(matrix_direct_taus,4,tau)) {
        check_site(base,shifted,tau,r,axis,0);
        check_site(base+volume-1,shifted+volume-1,tau,r,axis,volume-1);
    }
    MPI_Allreduce(local,global,truncations*pairs*2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    unsigned long long local_count = (unsigned long long)volume, count;
    MPI_Allreduce(&local_count,&count,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_COMM_WORLD);
    fail(count!=64ULL*64*64,"spatial source count");
    int bad = 0;
    for (int c=0; c<truncations; ++c) for (int p=0; p<pairs; ++p) {
        double re=global[c][p][0], im=global[c][p][1];
        if (!isfinite(re) || !isfinite(im) ||
            (r==32 && fabs(im/count)>1e-18+1e-10*fabs(re/count))) bad=1;
        combined[c][p][0]+=re;
        combined[c][p][1]+=im;
    }
    fail(bad,"finite profiles and half-box cancellation");
    emit_profiles(tau,r,axis,global,count);
}
