/* Exercise the production table reader and reduced profile rows for a single
   analytic endpoint pair. Replicate this pair over the volume for the reduction. */
#define main hard_cutoff_tests_main
#include "mixed_contractions.c"
#undef main

typedef unsigned long long count_type;
enum { MPI_DOUBLE=1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD };
static int myid=0, cfg=650, records=0;
static void fail(int bad, const char *message) { if (bad) {fprintf(stderr,"%s\n",message); exit(1);} }
static void MPI_Abort(int comm,int code) { (void)comm; exit(code); }
static void MPI_Allreduce(const void *in,void *out,int count,int type,int op,int comm)
{
    (void)op; (void)comm;
    if (type==MPI_DOUBLE) {
        for (int i=0;i<count;++i) ((double*)out)[i] = 262144.*((const double*)in)[i];
    } else {
        assert(type==MPI_UNSIGNED_LONG_LONG && count==1);
        *(count_type*)out = 262144ULL * *(const count_type*)in;
    }
}
static void kahan_add(double x,double *sum,double *correction)
{
    double corrected=x-*correction, next=*sum+corrected;
    *correction=(next-*sum)-corrected; *sum=next;
}
#include "matrix_plan.h"
#include "measurement.h"

int main(int argc,char **argv)
{
    assert(argc==2 || argc==3);
    if (argc==3) cfg=atoi(argv[2]);
    load_weights(argv[1]);
    endpoint_packet x={0};
    for (int d=0;d<3;++d) x.p[d][d].re=1.;
    x.v[0][1][0].re=1.;
    x.v[1][7][0].re=1.;
    x.v[1][63][0].re=2.;
    profile_sums sums={0};
    measure_radius(&x,&x,1,6,12,0,sums);
    return records==truncations*pairs ? 0 : 1;
}
