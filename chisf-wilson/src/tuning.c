
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include "gX12.h"
#include "g1bb.h"
#define ACTION "wilson"

static int integer(const char *s, int *v) {
    char *end;
    errno = 0;
    long n = strtol(s, &end, 10);
    if (errno || end == s || *end || n < INT_MIN || n > INT_MAX)
        return 0;
    *v = (int)n;
    return 1;
}

static _complex_ bulk(qdata d, _gamma_ g, int x, int np, int rank, int i) {
    _complex_ (*const f[])(qdata, _gamma_, int, int, int) = {gX12_1ab, gX12_2,   gX12_3ab, gX12_4ab,
                                                             gX12_5ab, gX12_6ab, gX12_7};
    return f[i](d, g, x, np, rank);
}

static _complex_ boundary(qdata d, int np, int rank, int i) {
    switch (i) {
    case 0:
        return g12_1ab(d, np, rank);
    case 1:
        return g12_2(d, np);
    case 2:
        return g12_3ab(d, np, rank);
    case 3:
        return g12_4ab(d, np);
    case 4:
        return g12_5ab(d, np, rank);
    case 5:
        return g12_6ab(d, np, rank);
    case 6:
        return g12_7(d, np);
    case 7:
        return g12_8ab(d, np, rank);
    case 8:
        return g12_9(d, np);
    case 9:
        return g12_10ab(d, np, rank);
    case 10:
        return g12_11ab(d, np);
    case 11:
        return g12_12ab(d, np, rank);
    default:
        return g12_13ab(d, np);
    }
}

int main(int argc, char **argv) {
    int rank, np, L = 0, x = 0, valid = argc == 5;
    double theta = 0;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &np);
    if (valid) {
        char *end;
        errno = 0;
        theta = strtod(argv[2], &end);
        valid = !errno && end != argv[2] && !*end && isfinite(theta) && fabs(theta) <= 4;
        valid = valid && integer(argv[1], &L) && integer(argv[4], &x);
        valid = valid && L >= 4 && L <= 128 && L % 2 == 0 && np <= L * L * L;
        valid =
            valid && (!strcmp(argv[3], "gA") || !strcmp(argv[3], "gP") || !strcmp(argv[3], "g1"));
        valid = valid &&
                ((!strcmp(argv[3], "g1") && x == 0) || (strcmp(argv[3], "g1") && x >= 1 && x < L));
    }
    if (!valid) {
        if (!rank)
            fprintf(stderr, "usage: tuning L theta gA|gP|g1 x0 (g1: x0=0)\n");
        MPI_Finalize();
        return 2;
    }
    qdata d = {0};
    d.L = L;
    d.T = L - 1;
    d.U = L + 1;
    d.theta = (_vector_){theta, theta, theta};
    d.m = 0;
    d.zf = 1;
    d.ds = .5;
    d.csw = 1;
    d.f1 = d.f3 = 0;
    d.f2 = d.f4 = 1;
    d.k_dir = 1;
    d.diag_g = 1;
    int bb = !strcmp(argv[3], "g1");
    _gamma_ g = bil_type(!strcmp(argv[3], "gA") ? 2 : 4);
    const char *names[] = {"tree", "m", "zf",  "ds", "1ab",  "2",    "3ab",  "4ab",  "5ab",
                           "6ab",  "7", "8ab", "9",  "10ab", "11ab", "12ab", "13ab", "raw"};
    int n = bb ? 13 : 7;
    _complex_ values[18] = {{0, 0}};
    double start = MPI_Wtime();
    if (!rank) {
        values[0] = bb ? g12_tree(d) : gX12_tree(d, g, x);
        values[1] = bb ? g12_m0(d) : gX12_m0(d, g, x);
        values[2] = bb ? g12_zf(d) : gX12_zf(d, g, x);
        values[3] = bb ? g12_ds(d) : gX12_ds(d, g, x);
    }
    for (int i = 0; i < n; ++i) {
        _complex_ z = bb ? boundary(d, np, rank, i) : bulk(d, g, x, np, rank, i);
        double local[] = {z.re, z.im}, sum[2];
        MPI_Reduce(local, sum, 2, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        if (!rank) {
            values[4 + i] = (_complex_){sum[0], sum[1]};
            values[17].re += sum[0];
            values[17].im += sum[1];
            fprintf(stderr, "%s L=%d theta=%.3g %s x0=%d diagram=%s elapsed=%.3f s\n", ACTION, L,
                    theta, argv[3], x, names[4 + i], MPI_Wtime() - start);
            fflush(stderr);
        }
    }
    int finite = 1;
    if (!rank)
        for (int i = 0; i < 18; ++i)
            if (!isfinite(values[i].re) || !isfinite(values[i].im))
                finite = 0;
    MPI_Bcast(&finite, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (!finite)
        MPI_Abort(MPI_COMM_WORLD, 4);
    if (!rank) {
        printf("{\"schema\":1,\"action\":\"%s\",\"L\":%d,\"theta\":%.17g,\"observable\":\"%s\","
               "\"x0\":%d,\"flavour\":\"ud\",\"m0\":0,\"zf0\":1,\"ds0\":0.5,\"csw\":1,"
               "\"Nc\":3,\"np\":%d,\"seconds\":%.9g,\"values\":{",
               ACTION, L, theta, argv[3], x, np, MPI_Wtime() - start);
        for (int i = 0; i < 4 + n; ++i)
            printf("\"%s\":[%.17e,%.17e],", names[i], values[i].re, values[i].im);
        printf("\"raw\":[%.17e,%.17e]}}\n", values[17].re, values[17].im);
        if (fflush(stdout) || ferror(stdout))
            MPI_Abort(MPI_COMM_WORLD, 5);
    }
    MPI_Finalize();
    return 0;
}
