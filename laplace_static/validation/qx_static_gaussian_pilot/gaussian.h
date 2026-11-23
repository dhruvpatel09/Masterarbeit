/* Ordered source/sink weights of the spatial Laplacian kernels. */
#ifndef QX_GAUSSIAN_H
#define QX_GAUSSIAN_H

enum { widths = 4, flat = widths, profiles = widths + 1, truncations = 2,
       pairs = widths * widths + 1, low_modes = 40 };
static const int retained[truncations] = {low_modes, NV};
static const char *const names[profiles] = {"g004", "g007", "g010", "g040", "flat"};

typedef double slice_weights[NV][profiles];
typedef qcd_complex_16 profile_values[truncations][pairs];

static int src_of(int pair) { return pair == pairs-1 ? flat : pair / widths; }
static int snk_of(int pair) { return pair == pairs-1 ? flat : pair % widths; }

static void mode_weights(double lambda, double weights[profiles])
{
    static const double sigma[widths] = {.004, .007, .010, .040};
    for (int k=0; k<widths; ++k) {
        double z = (lambda - .010) / sigma[k];
        weights[k] = exp(-.5*z*z);
    }
    weights[flat] = 1.;
}

static inline void add_weighted(qcd_complex_16 *sum, qcd_complex_16 value, double weight)
{
    sum->re += weight * value.re;
    sum->im += weight * value.im;
}

/* Sum one spatial kernel per profile at each physical endpoint. Take snapshots
   after modes 40 and 100 so both truncations share links, loads and translations. */
static void gaussian_values(const endpoint_packet *x, const endpoint_packet *y,
                            const slice_weights src, const slice_weights snk,
                            profile_values out)
{
    qcd_complex_16 source[profiles][3][3] = {0}, sink[profiles][3][3] = {0};
    qcd_complex_16 dagger[3][3];
    mat3_adjoint(dagger, x->p);
    for (int n=0; n<NV; ++n) {
        for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
            qcd_complex_16 a = qcd_CMUL(x->v[0][n][i], qcd_CONJ(y->v[0][n][j]));
            qcd_complex_16 b = qcd_CMUL(y->v[1][n][i], qcd_CONJ(x->v[1][n][j]));
            for (int k=0; k<profiles; ++k) {
                add_weighted(&source[k][i][j], a, src[n][k]);
                add_weighted(&sink[k][i][j], b, snk[n][k]);
            }
        }
        if (n+1 != low_modes && n+1 != NV) continue;
        int cut = n+1 == low_modes ? 0 : 1;
        for (int k=0; k<profiles; ++k) {
            qcd_complex_16 a[3][3], transported[3][3], value[3][3];
            mat3_mul(a, y->p, sink[k]);
            mat3_mul(transported, a, dagger);
            if (k == flat) {
                mat3_mul(value, transported, source[flat]);
                out[cut][pairs-1] = mat3_trace(value);
            } else {
                for (int s=0; s<widths; ++s) {
                    mat3_mul(value, transported, source[s]);
                    out[cut][s*widths+k] = mat3_trace(value);
                }
            }
        }
    }
}

/* Independent double sum over temporal perambulators at two spatial sites. */
static void gaussian_direct(const endpoint_packet *x, const endpoint_packet *y,
                            const slice_weights src, const slice_weights snk,
                            profile_values out)
{
    memset(out, 0, sizeof(profile_values));
    for (int i=0; i<NV; ++i) for (int j=0; j<NV; ++j) {
        qcd_complex_16 a = packet_tau(x,i,j), b = packet_tau(y,i,j);
        qcd_complex_16 product = qcd_CMUL(b,qcd_CONJ(a));
        for (int p=0; p<pairs; ++p) {
            double w = src[i][src_of(p)] * snk[j][snk_of(p)];
            add_weighted(&out[1][p], product, w);
            if (i<low_modes && j<low_modes) add_weighted(&out[0][p], product, w);
        }
    }
}
#endif
