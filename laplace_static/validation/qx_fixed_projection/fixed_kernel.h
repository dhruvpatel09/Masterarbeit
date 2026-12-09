#ifndef QX_FIXED_KERNEL_H
#define QX_FIXED_KERNEL_H

typedef qcd_complex_16 fixed_weights[NV];

static void combine_weights(fixed_weights out, const slice_weights weights,
                            const qcd_complex_16 coefficients[widths])
{
    for (int mode=0; mode<NV; ++mode) {
        out[mode] = (qcd_complex_16){0., 0.};
        for (int profile=0; profile<widths; ++profile) {
            out[mode].re += weights[mode][profile] * coefficients[profile].re;
            out[mode].im += weights[mode][profile] * coefficients[profile].im;
        }
    }
}

/* C is indexed [sink, source]. The transported sink kernel uses the
   conjugated weights, so the independent endpoint loop equals v^dagger C v. */
static qcd_complex_16 fixed_value(const endpoint_packet *x, const endpoint_packet *y,
                                  const fixed_weights src, const fixed_weights snk)
{
    qcd_complex_16 source[3][3] = {0}, sink[3][3] = {0};
    for (int mode=0; mode<NV; ++mode) {
        for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
            qcd_complex_16 a = qcd_CMUL(x->v[0][mode][i], qcd_CONJ(y->v[0][mode][j]));
            qcd_complex_16 b = qcd_CMUL(y->v[1][mode][i], qcd_CONJ(x->v[1][mode][j]));
            source[i][j] = qcd_CADD(source[i][j], qcd_CMUL(src[mode], a));
            sink[i][j] = qcd_CADD(sink[i][j], qcd_CMUL(qcd_CONJ(snk[mode]), b));
        }
    }
    qcd_complex_16 dagger[3][3], a[3][3], b[3][3], loop[3][3];
    mat3_adjoint(dagger, x->p);
    mat3_mul(a, y->p, sink);
    mat3_mul(b, a, dagger);
    mat3_mul(loop, b, source);
    return mat3_trace(loop);
}
#endif
