/* Included after the validated dense Gaussian measurement helpers. */
#include "fixed_kernel.h"

static fixed_weights fixed_source, fixed_sink;

static void load_fixed_weights(const char *path)
{
    FILE *file = fopen(path, "r");
    fail(file == NULL, "open fixed-vector coefficients");
    qcd_complex_16 coefficients[widths];
    int bad = 0;
    double norm = 0.;
    for (int j=0; j<widths; ++j) {
        char label[32];
        double re, im;
        if (fscanf(file, "%31s %lf %lf", label, &re, &im) != 3 ||
            strcmp(label, names[j]) != 0 || !isfinite(re) || !isfinite(im)) {
            bad = 1;
            break;
        }
        coefficients[j] = (qcd_complex_16){re, im};
        norm = fmax(norm, hypot(re, im));
    }
    char extra;
    if (fscanf(file, " %c", &extra) != EOF || ferror(file)) bad = 1;
    fclose(file);
    fail(bad || !isfinite(norm) || norm == 0., "invalid fixed-vector coefficients");
    combine_weights(fixed_source, weights[0], coefficients);
    combine_weights(fixed_sink, weights[FIXED_TAU], coefficients);
}

static void emit_fixed(int axis, const double sums[2], unsigned long long count)
{
    if (myid) return;
    printf("FIXED_LOOP cfg=%d t0=%d tau=%d R=%d axis=%d Nv=%d Nsrc=%llu re=%.17e im=%.17e\n",
           cfg, MATRIX_T0, FIXED_TAU, FIXED_R, axis, NV, count, sums[0]/count, sums[1]/count);
}

static void measure_fixed(const endpoint_packet *x, const endpoint_packet *y,
                          long volume, int axis, double combined[2])
{
    double local[2] = {0.}, correction[2] = {0.}, global[2];
    int bad = 0;
    for (long site=0; site<volume; ++site) {
        qcd_complex_16 value = fixed_value(&x[site], &y[site], fixed_source, fixed_sink);
        if (!isfinite(value.re) || !isfinite(value.im)) bad = 1;
        kahan_add(value.re, &local[0], &correction[0]);
        kahan_add(value.im, &local[1], &correction[1]);
    }
    fail(bad, "nonfinite fixed-vector loop");
    MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    unsigned long long local_count = (unsigned long long)volume, count;
    MPI_Allreduce(&local_count, &count, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    fail(count != 64ULL*64*64 || !isfinite(global[0]) || !isfinite(global[1]),
         "fixed-vector reduction or source count");
    emit_fixed(axis, global, count);
    for (int i=0; i<2; ++i) combined[i] += global[i];
}
