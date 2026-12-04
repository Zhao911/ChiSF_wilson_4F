#include <stdio.h>
#include <lapacke.h>
#include <complex.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>
#include <alloc.h>
#include <dinvert.h>
#include <qutils.h>
#include <vutils.h>
#include <spinflavour.h>
#include <g1bb.h>
#include <gV12.h>
#include <pcac.h>
#include <gX12.h>
#include <GAXY.h>
#include <GBXY.h>
#include <GkAXY.h>
#include <GkBXY.h>
#include "input.h"

static void csum(void *input, void *accum, int *len, MPI_Datatype *dptr) {
    (void)dptr;
    const _complex_ *in = input;
    _complex_ *inout = accum;
    _complex_ f;
    int i;
    for (i = 0; i < *len; i++) {
        f.re = in->re + inout->re;
        f.im = in->im + inout->im;
        *inout = f;
        in++;
        inout++;
    }
}
static void cfsum(void *input, void *accum, int *len, MPI_Datatype *dptr) {
    (void)dptr;
    const _flavourC_ *in = input;
    _flavourC_ *inout = accum;
    _flavourC_ f;
    int i;
    for (i = 0; i < *len; i++) {
        f.u.re = in->u.re + inout->u.re;
        f.u.im = in->u.im + inout->u.im;
        f.d.re = in->d.re + inout->d.re;
        f.d.im = in->d.im + inout->d.im;
        *inout = f;
        in++;
        inout++;
    }
}
static void measure_g1(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype ctype, MPI_Op cSum,
                       FILE *outfile) {
    double sr, si;

    _complex_ *local_g12 = calloc(17, sizeof(_complex_)), *g12 = calloc(17, sizeof(_complex_));
    local_g12[0] = g12_tree(dat_tree);
    local_g12[1] = g12_1ab(dat_tree, p, my_rank);
    local_g12[2] = g12_2(dat_tree, p);
    local_g12[3] = g12_3ab(dat_tree, p, my_rank);
    local_g12[4] = g12_4ab(dat_tree, p);
    local_g12[5] = g12_5ab(dat_tree, p, my_rank);
    local_g12[6] = g12_6ab(dat_tree, p, my_rank);
    local_g12[7] = g12_7(dat_tree, p);
    local_g12[8] = g12_8ab(dat_tree, p, my_rank);
    local_g12[9] = g12_9(dat_tree, p);
    local_g12[10] = g12_10ab(dat_tree, p, my_rank);
    local_g12[11] = g12_11ab(dat_tree, p);
    local_g12[12] = g12_12ab(dat_tree, p, my_rank);
    local_g12[13] = g12_13ab(dat_tree, p);
    local_g12[14] = g12_m0(dat_tree);
    local_g12[15] = g12_zf(dat_tree);
    local_g12[16] = g12_ds(dat_tree);
    MPI_Reduce(local_g12, g12, 17, ctype, cSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_g12);

    if (my_rank == 0) {
        sr = 0;
        si = 0;
        for (int i = 1; i < 14; i++) {
            sr += g12[i].re;
            si += g12[i].im;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "g1_%s_tree=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[0].re / ((double)p), g12[0].im / ((double)p));
        fprintf(outfile, "g1_%s_1ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[1].re, g12[1].im);
        fprintf(outfile, "g1_%s_2=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), g12[2].re,
                g12[2].im);
        fprintf(outfile, "g1_%s_3ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[3].re, g12[3].im);
        fprintf(outfile, "g1_%s_4ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[4].re, g12[4].im);
        fprintf(outfile, "g1_%s_5ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[5].re, g12[5].im);
        fprintf(outfile, "g1_%s_6ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[6].re, g12[6].im);
        fprintf(outfile, "g1_%s_7=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), g12[7].re,
                g12[7].im);
        fprintf(outfile, "g1_%s_8ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[8].re, g12[8].im);
        fprintf(outfile, "g1_%s_9=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), g12[9].re,
                g12[9].im);
        fprintf(outfile, "g1_%s_10ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[10].re, g12[10].im);
        fprintf(outfile, "g1_%s_11ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[11].re, g12[11].im);
        fprintf(outfile, "g1_%s_12ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[12].re, g12[12].im);
        fprintf(outfile, "g1_%s_13ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[13].re, g12[13].im);
        fprintf(outfile, "g1_%s_m0=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[14].re / ((double)p), g12[14].im / ((double)p));
        fprintf(outfile, "g1_%s_zf=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[15].re / ((double)p), g12[15].im / ((double)p));
        fprintf(outfile, "g1_%s_ds=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                g12[16].re / ((double)p), g12[16].im / ((double)p));
        fprintf(outfile, "g1_%s_1loop=\t%.15lf\t%.15lf\n\n", flav_type(dat_tree.f1, dat_tree.f2),
                sr, si);
    }
    free(g12);
}

static void measure_l1(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype ctype, MPI_Op cSum,
                       FILE *outfile) {
    double sr, si;
    _complex_ *local_l12 = calloc(17, sizeof(_complex_)), *l12 = calloc(17, sizeof(_complex_));
    local_l12[0] = Csum3(l12_tree(dat_tree, 1), l12_tree(dat_tree, 2), l12_tree(dat_tree, 3));
    local_l12[1] = l12_1ab(dat_tree, p, my_rank);
    local_l12[2] = l12_2(dat_tree, p);
    local_l12[3] = l12_3ab(dat_tree, p, my_rank);
    local_l12[4] = l12_4ab(dat_tree, p);
    local_l12[5] = l12_5ab(dat_tree, p, my_rank);
    local_l12[6] = l12_6ab(dat_tree, p, my_rank);
    local_l12[7] = l12_7(dat_tree, p);
    local_l12[8] = l12_8ab(dat_tree, p, my_rank);
    local_l12[9] = l12_9(dat_tree, p);
    local_l12[10] = l12_10ab(dat_tree, p, my_rank);
    local_l12[11] = l12_11ab(dat_tree, p);
    local_l12[12] = l12_12ab(dat_tree, p, my_rank);
    local_l12[13] = l12_13ab(dat_tree, p);
    local_l12[14] = l12_m0(dat_tree);
    local_l12[15] = l12_zf(dat_tree);
    local_l12[16] = l12_ds(dat_tree);
    MPI_Reduce(local_l12, l12, 17, ctype, cSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_l12);
    if (my_rank == 0) {
        si = 0;
        sr = 0;
        for (int i = 1; i < 14; i++) {
            sr += l12[i].re;
            si += l12[i].im;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "l1_%s_tree=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                l12[0].re / p, l12[0].im / p);
        fprintf(outfile, "l1_%s_1ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[1].re,
                l12[1].im);
        fprintf(outfile, "l1_%s_2=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[2].re,
                l12[2].im);
        fprintf(outfile, "l1_%s_3ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[3].re,
                l12[3].im);
        fprintf(outfile, "l1_%s_4ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[4].re,
                l12[4].im);
        fprintf(outfile, "l1_%s_5ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[5].re,
                l12[5].im);
        fprintf(outfile, "l1_%s_6ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[6].re,
                l12[6].im);
        fprintf(outfile, "l1_%s_7=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[7].re,
                l12[7].im);
        fprintf(outfile, "l1_%s_8ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[8].re,
                l12[8].im);
        fprintf(outfile, "l1_%s_9=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2), l12[9].re,
                l12[9].im);
        fprintf(outfile, "l1_%s_10ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                l12[10].re, l12[10].im);
        fprintf(outfile, "l1_%s_11ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                l12[11].re, l12[11].im);
        fprintf(outfile, "l1_%s_12ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                l12[12].re, l12[12].im);
        fprintf(outfile, "l1_%s_13ab=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                l12[13].re, l12[13].im);
        fprintf(outfile, "l1_%s_m0=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                l12[14].re / p, l12[14].im / p);
        fprintf(outfile, "l1_%s_zf=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                l12[15].re / p, l12[15].im / p);
        fprintf(outfile, "l1_%s_ds=%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                l12[16].re / p, l12[16].im / p);
        fprintf(outfile, "l1_%s_1loop=%.15lf\t%.15lf\n\n", flav_type(dat_tree.f1, dat_tree.f2), sr,
                si);
    }
    free(l12);
}

static void measure_gX(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype ctype, MPI_Op cSum,
                       FILE *outfile) {
    double sr, si;
    _complex_ *local_gX = calloc(11, sizeof(_complex_)), *gX = calloc(11, sizeof(_complex_));
    local_gX[0] = gX12_tree(dat_tree, bil_type(dat_tree.bil), x0);
    local_gX[1] = gX12_1ab(dat_tree, bil_type(dat_tree.bil), x0, p, my_rank);
    local_gX[2] = gX12_2(dat_tree, bil_type(dat_tree.bil), x0, p, my_rank);
    local_gX[3] = gX12_3ab(dat_tree, bil_type(dat_tree.bil), x0, p, my_rank);
    local_gX[4] = gX12_4ab(dat_tree, bil_type(dat_tree.bil), x0, p, my_rank);
    local_gX[5] = gX12_5ab(dat_tree, bil_type(dat_tree.bil), x0, p, my_rank);
    local_gX[6] = gX12_6ab(dat_tree, bil_type(dat_tree.bil), x0, p, my_rank);
    local_gX[7] = gX12_7(dat_tree, bil_type(dat_tree.bil), x0, p, my_rank);
    local_gX[8] = gX12_m0(dat_tree, bil_type(dat_tree.bil), x0);
    local_gX[9] = gX12_zf(dat_tree, bil_type(dat_tree.bil), x0);
    local_gX[10] = gX12_ds(dat_tree, bil_type(dat_tree.bil), x0);

    MPI_Reduce(local_gX, gX, 11, ctype, cSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_gX);
    if (my_rank == 0) {
        si = 0;
        sr = 0;
        for (int i = 1; i < 8; i++) {
            sr += gX[i].re;
            si += gX[i].im;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "g%s_%s_tree=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[0].re / p, gX[0].im / p);
        fprintf(outfile, "g%s_%s_1ab=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[1].re, gX[1].im);
        fprintf(outfile, "g%s_%s_2=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[2].re, gX[2].im);
        fprintf(outfile, "g%s_%s_3ab=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[3].re, gX[3].im);
        fprintf(outfile, "g%s_%s_4ab=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[4].re, gX[4].im);
        fprintf(outfile, "g%s_%s_5ab=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[5].re, gX[5].im);
        fprintf(outfile, "g%s_%s_6ab=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[6].re, gX[6].im);
        fprintf(outfile, "g%s_%s_7=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[7].re, gX[7].im);
        fprintf(outfile, "g%s_%s_m0=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[8].re / p, gX[8].im / p);
        fprintf(outfile, "g%s_%s_zf=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[9].re / p, gX[9].im / p);
        fprintf(outfile, "g%s_%s_ds=\t%.14e\t%.14e\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), gX[10].re / p, gX[10].im / p);
        fprintf(outfile, "g%s_%s_1loop=\t%.15lf\t%.15lf\n\n", bil_name(dat_tree.bil),
                flav_type(dat_tree.f1, dat_tree.f2), sr, si);
    }
    free(gX);
}

static void measure_gV(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype cftype,
                       MPI_Op cfSum, FILE *outfile) {
    double sr, si;
    _flavourC_ *local_gV = calloc(14, sizeof(_flavourC_)), *gV = calloc(14, sizeof(_flavourC_));
    local_gV[0] = gV12_tree(dat_tree, x0);
    local_gV[1] = gV12_1ab(dat_tree, x0, p, my_rank);
    local_gV[2] = gV12_2(dat_tree, x0, p, my_rank);
    local_gV[3] = gV12_3ab(dat_tree, x0, p, my_rank);
    local_gV[4] = gV12_4ab(dat_tree, x0, p, my_rank);
    local_gV[5] = gV12_5ab(dat_tree, x0, p, my_rank);
    local_gV[6] = gV12_6ab(dat_tree, x0, p, my_rank);
    local_gV[7] = gV12_7(dat_tree, x0, p, my_rank);
    local_gV[8] = gV12_8ab(dat_tree, x0, p, my_rank);
    local_gV[9] = gV12_9ab(dat_tree, x0, p, my_rank);
    local_gV[10] = gV12_10ab(dat_tree, x0, p, my_rank);
    local_gV[11] = gV12_m0(dat_tree, x0);
    local_gV[12] = gV12_zf(dat_tree, x0);
    local_gV[13] = gV12_ds(dat_tree, x0);

    MPI_Reduce(local_gV, gV, 14, cftype, cfSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_gV);
    if (my_rank == 0) {
        si = 0;
        sr = 0;
        for (int i = 1; i < 11; i++) {
            si += Cdiff2(gV[i].u, gV[i].d).im;
            sr += Cdiff2(gV[i].u, gV[i].d).re;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "gVt_%s_tree=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[0].u, gV[0].d).re / p, Cdiff2(gV[0].u, gV[0].d).im / p);
        fprintf(outfile, "gVt_%s_1ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[1].u, gV[1].d).re, Cdiff2(gV[1].u, gV[1].d).im);
        fprintf(outfile, "gVt_%s_2=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[2].u, gV[2].d).re, Cdiff2(gV[2].u, gV[2].d).im);
        fprintf(outfile, "gVt_%s_3ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[3].u, gV[3].d).re, Cdiff2(gV[3].u, gV[3].d).im);
        fprintf(outfile, "gVt_%s_4ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[4].u, gV[4].d).re, Cdiff2(gV[4].u, gV[4].d).im);
        fprintf(outfile, "gVt_%s_5ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[5].u, gV[5].d).re, Cdiff2(gV[5].u, gV[5].d).im);
        fprintf(outfile, "gVt_%s_6ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[6].u, gV[6].d).re, Cdiff2(gV[6].u, gV[6].d).im);
        fprintf(outfile, "gVt_%s_7=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[7].u, gV[7].d).re, Cdiff2(gV[7].u, gV[7].d).im);
        fprintf(outfile, "gVt_%s_8ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[8].u, gV[8].d).re, Cdiff2(gV[8].u, gV[8].d).im);
        fprintf(outfile, "gVt_%s_9ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[9].u, gV[9].d).re, Cdiff2(gV[9].u, gV[9].d).im);
        fprintf(outfile, "gVt_%s_10ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[10].u, gV[10].d).re, Cdiff2(gV[10].u, gV[10].d).im);
        fprintf(outfile, "gVt_%s_m0=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[11].u, gV[11].d).re / p, Cdiff2(gV[11].u, gV[11].d).im / p);
        fprintf(outfile, "gVt_%s_zf=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[12].u, gV[12].d).re / p, Cdiff2(gV[12].u, gV[12].d).im / p);
        fprintf(outfile, "gVt_%s_ds=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(gV[13].u, gV[13].d).re / p, Cdiff2(gV[13].u, gV[13].d).im / p);
        fprintf(outfile, "gVt_%s_1loop=\t%.15lf\t%.15lf\n\n", flav_type(dat_tree.f1, dat_tree.f2),
                sr, si);
    }
    free(gV);
}

static void measure_lV(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype cftype,
                       MPI_Op cfSum, FILE *outfile) {
    double sr, si;
    _flavourC_ *local_lV = calloc(14, sizeof(_flavourC_)), *lV = calloc(14, sizeof(_flavourC_));
    local_lV[0] = lV12_tree(dat_tree, x0);
    local_lV[1] = lV12_1ab(dat_tree, x0, p, my_rank);
    local_lV[2] = lV12_2(dat_tree, x0, p, my_rank);
    local_lV[3] = lV12_3ab(dat_tree, x0, p, my_rank);
    local_lV[4] = lV12_4ab(dat_tree, x0, p, my_rank);
    local_lV[5] = lV12_5ab(dat_tree, x0, p, my_rank);
    local_lV[6] = lV12_6ab(dat_tree, x0, p, my_rank);
    local_lV[7] = lV12_7(dat_tree, x0, p, my_rank);
    local_lV[8] = lV12_8(dat_tree, x0, p, my_rank);
    local_lV[9] = lV12_9ab(dat_tree, x0, p, my_rank);
    local_lV[10] = lV12_10ab(dat_tree, x0, p, my_rank);
    local_lV[11] = lV12_m0(dat_tree, x0);
    local_lV[12] = lV12_zf(dat_tree, x0);
    local_lV[13] = lV12_ds(dat_tree, x0);

    MPI_Reduce(local_lV, lV, 14, cftype, cfSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_lV);
    if (my_rank == 0) {
        si = 0;
        sr = 0;
        for (int i = 1; i < 11; i++) {
            si += Cdiff2(lV[i].u, lV[i].d).im;
            sr += Cdiff2(lV[i].u, lV[i].d).re;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "lVt_%s_tree=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[0].u, lV[0].d).re / p, Cdiff2(lV[0].u, lV[0].d).im / p);
        fprintf(outfile, "lVt_%s_1ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[1].u, lV[1].d).re, Cdiff2(lV[1].u, lV[1].d).im);
        fprintf(outfile, "lVt_%s_2=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[2].u, lV[2].d).re, Cdiff2(lV[2].u, lV[2].d).im);
        fprintf(outfile, "lVt_%s_3ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[3].u, lV[3].d).re, Cdiff2(lV[3].u, lV[3].d).im);
        fprintf(outfile, "lVt_%s_4ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[4].u, lV[4].d).re, Cdiff2(lV[4].u, lV[4].d).im);
        fprintf(outfile, "lVt_%s_5ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[5].u, lV[5].d).re, Cdiff2(lV[5].u, lV[5].d).im);
        fprintf(outfile, "lVt_%s_6ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[6].u, lV[6].d).re, Cdiff2(lV[6].u, lV[6].d).im);
        fprintf(outfile, "lVt_%s_7=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[7].u, lV[7].d).re, Cdiff2(lV[7].u, lV[7].d).im);
        fprintf(outfile, "lVt_%s_8=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[8].u, lV[8].d).re, Cdiff2(lV[8].u, lV[8].d).im);
        fprintf(outfile, "lVt_%s_9ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[9].u, lV[9].d).re, Cdiff2(lV[9].u, lV[9].d).im);
        fprintf(outfile, "lVt_%s_10ab=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[10].u, lV[10].d).re, Cdiff2(lV[10].u, lV[10].d).im);
        fprintf(outfile, "lVt_%s_m0=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[11].u, lV[11].d).re / p, Cdiff2(lV[11].u, lV[11].d).im / p);
        fprintf(outfile, "lVt_%s_zf=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[12].u, lV[12].d).re / p, Cdiff2(lV[12].u, lV[12].d).im / p);
        fprintf(outfile, "lVt_%s_ds=\t%.14e\t%.14e\n", flav_type(dat_tree.f1, dat_tree.f2),
                Cdiff2(lV[13].u, lV[13].d).re / p, Cdiff2(lV[13].u, lV[13].d).im / p);
        fprintf(outfile, "lVt_%s_1loop=\t%.15lf\t%.15lf\n\n", flav_type(dat_tree.f1, dat_tree.f2),
                sr, si);
    }
    free(lV);
}

static void measure_GA(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype ctype, MPI_Op cSum,
                       FILE *outfile) {
    double sr, si;
    _complex_ *local_GA = calloc(11, sizeof(_complex_)), *GA = calloc(11, sizeof(_complex_));
    local_GA[0] = GA_XY_tree(dat_tree, x0);
    local_GA[1] = GA_XY_1abcd(dat_tree, x0, p, my_rank);
    local_GA[2] = GA_XY_2ab(dat_tree, x0, p, my_rank);
    local_GA[3] = GA_XY_3abcd(dat_tree, x0, p, my_rank);
    local_GA[4] = GA_XY_4abcd(dat_tree, x0, p, my_rank);
    local_GA[5] = GA_XY_5abcd(dat_tree, x0, p, my_rank);
    local_GA[6] = GA_XY_6abcd(dat_tree, x0, p, my_rank);
    local_GA[7] = GA_XY_7ab(dat_tree, x0, p, my_rank);
    local_GA[8] = GA_XY_m0(dat_tree, x0);
    local_GA[9] = GA_XY_zf(dat_tree, x0);
    local_GA[10] = GA_XY_ds(dat_tree, x0);

    MPI_Reduce(local_GA, GA, 11, ctype, cSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_GA);
    if (my_rank == 0) {
        si = 0;
        sr = 0;
        for (int i = 1; i < 8; i++) {
            sr += GA[i].re;
            si += GA[i].im;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "GA%s_%s%s_tree=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4),
                GA[0].re / p, GA[0].im / p);
        fprintf(outfile, "GA%s_%s%s_1abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GA[1].re,
                GA[1].im);
        fprintf(outfile, "GA%s_%s%s_2ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GA[2].re,
                GA[2].im);
        fprintf(outfile, "GA%s_%s%s_3abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GA[3].re,
                GA[3].im);
        fprintf(outfile, "GA%s_%s%s_4abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GA[4].re,
                GA[4].im);
        fprintf(outfile, "GA%s_%s%s_5abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GA[5].re,
                GA[5].im);
        fprintf(outfile, "GA%s_%s%s_6abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GA[6].re,
                GA[6].im);
        fprintf(outfile, "GA%s_%s%s_7ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GA[7].re,
                GA[7].im);
        fprintf(outfile, "GA%s_%s%s_m0=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4),
                GA[8].re / p, GA[8].im / p);
        fprintf(outfile, "GA%s_%s%s_zf=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4),
                GA[9].re / p, GA[9].im / p);
        fprintf(outfile, "GA%s_%s%s_ds=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4),
                GA[10].re / p, GA[10].im / p);
        fprintf(outfile, "GA%s_%s%s_1loop=\t%.15lf\t%.15lf\n\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), sr, si);
    }
    free(GA);
}

static void measure_GkA(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype ctype, MPI_Op cSum,
                        FILE *outfile) {
    double sr, si;

    _complex_ *local_GkA = calloc(11, sizeof(_complex_)), *GkA = calloc(11, sizeof(_complex_));
    local_GkA[0] = GkA_XY_tree(dat_tree, x0);
    local_GkA[1] = GkA_XY_1abcd(dat_tree, x0, p, my_rank);
    local_GkA[2] = GkA_XY_2ab(dat_tree, x0, p, my_rank);
    local_GkA[3] = GkA_XY_3abcd(dat_tree, x0, p, my_rank);
    local_GkA[4] = GkA_XY_4abcd(dat_tree, x0, p, my_rank);
    local_GkA[5] = GkA_XY_5abcd(dat_tree, x0, p, my_rank);
    local_GkA[6] = GkA_XY_6abcd(dat_tree, x0, p, my_rank);
    local_GkA[7] = GkA_XY_7ab(dat_tree, x0, p, my_rank);
    local_GkA[8] = GkA_XY_m0(dat_tree, x0);
    local_GkA[9] = GkA_XY_zf(dat_tree, x0);
    local_GkA[10] = GkA_XY_ds(dat_tree, x0);

    MPI_Reduce(local_GkA, GkA, 11, ctype, cSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_GkA);
    if (my_rank == 0) {
        si = 0;
        sr = 0;
        for (int i = 1; i < 8; i++) {
            sr += GkA[i].re;
            si += GkA[i].im;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "GkA%s_%s%s_tree=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4),
                GkA[0].re / p, GkA[0].im / p);
        fprintf(outfile, "GkA%s_%s%s_1abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GkA[1].re,
                GkA[1].im);
        fprintf(outfile, "GkA%s_%s%s_2ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GkA[2].re,
                GkA[2].im);
        fprintf(outfile, "GkA%s_%s%s_3abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GkA[3].re,
                GkA[3].im);
        fprintf(outfile, "GkA%s_%s%s_4abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GkA[4].re,
                GkA[4].im);
        fprintf(outfile, "GkA%s_%s%s_5abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GkA[5].re,
                GkA[5].im);
        fprintf(outfile, "GkA%s_%s%s_6abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GkA[6].re,
                GkA[6].im);
        fprintf(outfile, "GkA%s_%s%s_7ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), GkA[7].re,
                GkA[7].im);
        fprintf(outfile, "GkA%s_%s%s_m0=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4),
                GkA[8].re / p, GkA[8].im / p);
        fprintf(outfile, "GkA%s_%s%s_zf=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4),
                GkA[9].re / p, GkA[9].im / p);
        fprintf(outfile, "GkA%s_%s%s_ds=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4),
                GkA[10].re / p, GkA[10].im / p);
        fprintf(outfile, "GkA%s_%s%s_1loop=\t%.15lf\t%.15lf\n\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f2), flav_type(dat_tree.f3, dat_tree.f4), sr, si);
    }
    free(GkA);
}

static void measure_GB(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype ctype, MPI_Op cSum,
                       FILE *outfile) {
    double sr, si;

    _complex_ *local_GB = calloc(17, sizeof(_complex_)), *GB = calloc(17, sizeof(_complex_));
    local_GB[0] = GB_XY_tree(dat_tree, x0);
    local_GB[1] = GB_XY_1abcd(dat_tree, x0, p, my_rank);
    local_GB[2] = GB_XY_2ab(dat_tree, x0, p, my_rank);
    local_GB[3] = GB_XY_3abcd(dat_tree, x0, p, my_rank);
    local_GB[4] = GB_XY_4abcd(dat_tree, x0, p, my_rank);
    local_GB[5] = GB_XY_5abcd(dat_tree, x0, p, my_rank);
    local_GB[6] = GB_XY_6abcd(dat_tree, x0, p, my_rank);
    local_GB[7] = GB_XY_7ab(dat_tree, x0, p, my_rank);
    local_GB[8] = GB_XY_8ab(dat_tree, x0, p, my_rank);
    local_GB[9] = GB_XY_9ab(dat_tree, x0, p, my_rank);
    local_GB[10] = GB_XY_10abcd(dat_tree, x0, p, my_rank);
    local_GB[11] = GB_XY_11abcd(dat_tree, x0, p, my_rank);
    local_GB[12] = GB_XY_12ab(dat_tree, x0, p, my_rank);
    local_GB[13] = GB_XY_13ab(dat_tree, x0, p, my_rank);
    local_GB[14] = GB_XY_m0(dat_tree, x0);
    local_GB[15] = GB_XY_zf(dat_tree, x0);
    local_GB[16] = GB_XY_ds(dat_tree, x0);

    MPI_Reduce(local_GB, GB, 17, ctype, cSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_GB);
    if (my_rank == 0) {
        si = 0;
        sr = 0;
        for (int i = 1; i < 14; i++) {
            sr += GB[i].re;
            si += GB[i].im;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "GB%s_%s%s_tree=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GB[0].re / p, GB[0].im / p);
        fprintf(outfile, "GB%s_%s%s_1abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[1].re,
                GB[1].im);
        fprintf(outfile, "GB%s_%s%s_2ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[2].re,
                GB[2].im);
        fprintf(outfile, "GB%s_%s%s_3abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[3].re,
                GB[3].im);
        fprintf(outfile, "GB%s_%s%s_4abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[4].re,
                GB[4].im);
        fprintf(outfile, "GB%s_%s%s_5abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[5].re,
                GB[5].im);
        fprintf(outfile, "GB%s_%s%s_6abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[6].re,
                GB[6].im);
        fprintf(outfile, "GB%s_%s%s_7ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[7].re,
                GB[7].im);
        fprintf(outfile, "GB%s_%s%s_8ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[8].re,
                GB[8].im);
        fprintf(outfile, "GB%s_%s%s_9ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[9].re,
                GB[9].im);
        fprintf(outfile, "GB%s_%s%s_10abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[10].re,
                GB[10].im);
        fprintf(outfile, "GB%s_%s%s_11abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[11].re,
                GB[11].im);
        fprintf(outfile, "GB%s_%s%s_12ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[12].re,
                GB[12].im);
        fprintf(outfile, "GB%s_%s%s_13ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GB[13].re,
                GB[13].im);
        fprintf(outfile, "GB%s_%s%s_m0=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GB[14].re / p, GB[14].im / p);
        fprintf(outfile, "GB%s_%s%s_zf=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GB[15].re / p, GB[15].im / p);
        fprintf(outfile, "GB%s_%s%s_ds=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GB[16].re / p, GB[16].im / p);
        fprintf(outfile, "GB%s_%s%s_1loop=\t%.15lf\t%.15lf\n\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), sr, si);
    }
    free(GB);
}

static void measure_GkB(qdata dat_tree, int x0, int p, int my_rank, MPI_Datatype ctype, MPI_Op cSum,
                        FILE *outfile) {
    double sr, si;

    _complex_ *local_GkB = calloc(17, sizeof(_complex_)), *GkB = calloc(17, sizeof(_complex_));
    local_GkB[0] = GkB_XY_tree(dat_tree, x0);
    local_GkB[1] = GkB_XY_1abcd(dat_tree, x0, p, my_rank);
    local_GkB[2] = GkB_XY_2ab(dat_tree, x0, p, my_rank);
    local_GkB[3] = GkB_XY_3abcd(dat_tree, x0, p, my_rank);
    local_GkB[4] = GkB_XY_4abcd(dat_tree, x0, p, my_rank);
    local_GkB[5] = GkB_XY_5abcd(dat_tree, x0, p, my_rank);
    local_GkB[6] = GkB_XY_6abcd(dat_tree, x0, p, my_rank);
    local_GkB[7] = GkB_XY_7ab(dat_tree, x0, p, my_rank);
    local_GkB[8] = GkB_XY_8ab(dat_tree, x0, p, my_rank);
    local_GkB[9] = GkB_XY_9ab(dat_tree, x0, p, my_rank);
    local_GkB[10] = GkB_XY_10abcd(dat_tree, x0, p, my_rank);
    local_GkB[11] = GkB_XY_11abcd(dat_tree, x0, p, my_rank);
    local_GkB[12] = GkB_XY_12ab(dat_tree, x0, p, my_rank);
    local_GkB[13] = GkB_XY_13ab(dat_tree, x0, p, my_rank);
    local_GkB[14] = GkB_XY_m0(dat_tree, x0);
    local_GkB[15] = GkB_XY_zf(dat_tree, x0);
    local_GkB[16] = GkB_XY_ds(dat_tree, x0);

    MPI_Reduce(local_GkB, GkB, 17, ctype, cSum, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    free(local_GkB);
    if (my_rank == 0) {
        si = 0;
        sr = 0;
        for (int i = 1; i < 14; i++) {
            sr += GkB[i].re;
            si += GkB[i].im;
        }
        fprintf(outfile,
                "latt_size=%d\nx0=%d\nm_c=%.14lf\nz_f=%.14lf\nd_s=%.14lf\ntheta=%f\nk_dir=%d\n\n",
                dat_tree.L, x0, dat_tree.m, dat_tree.zf, dat_tree.ds, dat_tree.theta.x,
                dat_tree.k_dir);
        fprintf(outfile, "GkB%s_%s%s_tree=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GkB[0].re / p, GkB[0].im / p);
        fprintf(outfile, "GkB%s_%s%s_1abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[1].re,
                GkB[1].im);
        fprintf(outfile, "GkB%s_%s%s_2ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[2].re,
                GkB[2].im);
        fprintf(outfile, "GkB%s_%s%s_3abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[3].re,
                GkB[3].im);
        fprintf(outfile, "GkB%s_%s%s_4abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[4].re,
                GkB[4].im);
        fprintf(outfile, "GkB%s_%s%s_5abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[5].re,
                GkB[5].im);
        fprintf(outfile, "GkB%s_%s%s_6abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[6].re,
                GkB[6].im);
        fprintf(outfile, "GkB%s_%s%s_7ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[7].re,
                GkB[7].im);
        fprintf(outfile, "GkB%s_%s%s_8ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[8].re,
                GkB[8].im);
        fprintf(outfile, "GkB%s_%s%s_9ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), GkB[9].re,
                GkB[9].im);
        fprintf(outfile, "GkB%s_%s%s_10abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GkB[10].re, GkB[10].im);
        fprintf(outfile, "GkB%s_%s%s_11abcd=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GkB[11].re, GkB[11].im);
        fprintf(outfile, "GkB%s_%s%s_12ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GkB[12].re, GkB[12].im);
        fprintf(outfile, "GkB%s_%s%s_13ab=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GkB[13].re, GkB[13].im);
        fprintf(outfile, "GkB%s_%s%s_m0=\t%.14e\t%.14e\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GkB[14].re / p, GkB[14].im / p);
        fprintf(outfile, "GkB%s_%s%s_zf=\t%.14le\t%.14le\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GkB[15].re / p, GkB[15].im / p);
        fprintf(outfile, "GkB%s_%s%s_ds=\t%.14le\t%.14le\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2),
                GkB[16].re / p, GkB[16].im / p);
        fprintf(outfile, "GkB%s_%s%s_1loop=\t%.15lf\t%.15lf\n\n", corr(dat_tree.corr_type),
                flav_type(dat_tree.f1, dat_tree.f4), flav_type(dat_tree.f3, dat_tree.f2), sr, si);
    }
    free(GkB);
}

int main(int argc, char **argv) {

    if (argc < 3) {
        fprintf(stderr, "Usage: %s <input-file|stdin> <output-file>\n", argv[0]);
        return EXIT_FAILURE;
    }

    int my_rank, p;
    qdata dat_tree;
    MPI_Op cSum, cfSum;
    MPI_Datatype ctype, cftype;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &p);
    MPI_Type_contiguous(2, MPI_DOUBLE, &ctype);
    MPI_Type_commit(&ctype);
    MPI_Type_contiguous(4, MPI_DOUBLE, &cftype);
    MPI_Type_commit(&cftype);
    MPI_Op_create(csum, 1, &cSum);
    MPI_Op_create(cfsum, 1, &cfSum);
    FILE *infile = NULL, *outfile = NULL;

    if (my_rank == 0) {
        outfile = fopen(argv[2], "w");
        if (outfile == NULL) {
            fprintf(stderr, "error opening output file %s\n", argv[2]);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    if (my_rank == 0) {
        if (strcmp(argv[1], "stdin") == 0) {
            infile = stdin;
        } else {
            infile = fopen(argv[1], "r");
            if (infile == NULL) {
                fprintf(stderr, "error opening input file %s\n", argv[1]);
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }
    }
    read_parameters(infile, &dat_tree, my_rank);
    if (my_rank == 0 && infile != NULL && infile != stdin) {
        fclose(infile);
    }
    int x0 = dat_tree.L / 2;
    if (dat_tree.read_f == 1) {
        FILE *inpar;
        int L;
        double m0, zf;
        int found = 0;
        if (my_rank == 0) {
            inpar = fopen("parameters.dat", "r");
            if (inpar == NULL) {
                fprintf(stderr, "error opening parameters.dat\n");
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
            while (fscanf(inpar, "%d %lf %lf", &L, &m0, &zf) == 3) {
                if (L == dat_tree.L) {
                    dat_tree.m = m0;
                    dat_tree.zf = zf;
                    found = 1;
                }
            }
            fclose(inpar);
            if (found == 0) {
                fprintf(stderr, "parameters.dat does not contain L=%d\n", dat_tree.L);
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }
        MPI_Bcast(&(dat_tree).m, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(&(dat_tree).zf, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    }
    if (dat_tree.comp_g1 == 1)
        measure_g1(dat_tree, x0, p, my_rank, ctype, cSum, outfile);
    if (dat_tree.comp_l1 == 1)
        measure_l1(dat_tree, x0, p, my_rank, ctype, cSum, outfile);
    if (dat_tree.comp_gX == 1)
        measure_gX(dat_tree, x0, p, my_rank, ctype, cSum, outfile);

    if (dat_tree.comp_gV == 1)
        measure_gV(dat_tree, x0, p, my_rank, cftype, cfSum, outfile);

    if (dat_tree.comp_lV == 1)
        measure_lV(dat_tree, x0, p, my_rank, cftype, cfSum, outfile);

    if (dat_tree.comp_GA == 1)
        measure_GA(dat_tree, x0, p, my_rank, ctype, cSum, outfile);
    if (dat_tree.comp_GkA == 1)
        measure_GkA(dat_tree, x0, p, my_rank, ctype, cSum, outfile);
    if (dat_tree.comp_GB == 1)
        measure_GB(dat_tree, x0, p, my_rank, ctype, cSum, outfile);
    if (dat_tree.comp_GkB == 1)
        measure_GkB(dat_tree, x0, p, my_rank, ctype, cSum, outfile);
    if (dat_tree.comp_par == 1) {

        dat_tree.f1 = 0;
        dat_tree.f2 = 1;
        dat_tree.bil = 2;
        FILE *outpar = NULL;
        if (my_rank == 0) {
            outpar = fopen("parameters.dat", "w");
            if (outpar == NULL) {
                fprintf(stderr, "error opening parameters.dat for writing\n");
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }
        double dmass, dzeta, dtree, mass, zeta, tree, delta1, epsilon1, delta, epsilon, det;
        int y0;
        for (dat_tree.L = 6; dat_tree.L < 50; dat_tree.L += 2) {
            dat_tree.U = dat_tree.L + 1;
            dat_tree.T = dat_tree.L - 1;
            y0 = dat_tree.L / 2;
            for (int i = 0; i < 15; i++) {
                tree = gX12_tree(dat_tree, bil_type(dat_tree.bil), y0).re;
                mass = gX12_m0(dat_tree, bil_type(dat_tree.bil), y0).re;
                zeta = gX12_zf(dat_tree, bil_type(dat_tree.bil), y0).re;
                dtree = Cdiff2(gX12_tree(dat_tree, bil_type(dat_tree.bil), y0 + 1),
                               gX12_tree(dat_tree, bil_type(dat_tree.bil), y0 - 1))
                            .re;
                dmass = Cdiff2(gX12_m0(dat_tree, bil_type(dat_tree.bil), y0 + 1),
                               gX12_m0(dat_tree, bil_type(dat_tree.bil), y0 - 1))
                            .re;
                dzeta = Cdiff2(gX12_zf(dat_tree, bil_type(dat_tree.bil), y0 + 1),
                               gX12_zf(dat_tree, bil_type(dat_tree.bil), y0 - 1))
                            .re;

                det = dmass * zeta - dzeta * mass;
                delta1 = (dzeta * tree - zeta * dtree) / (det * p);
                epsilon1 = (mass * dtree - dmass * tree) / (det * p);
                MPI_Allreduce(&delta1, &delta, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
                MPI_Allreduce(&epsilon1, &epsilon, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
                dat_tree.m += delta;
                dat_tree.zf += epsilon;
            }
            if (my_rank == 0) {
                fprintf(outpar, "%d\t%.14f\t%.14f\n", dat_tree.L, dat_tree.m, dat_tree.zf);
            }
        }
        if (my_rank == 0) {
            fclose(outpar);
        }
    }
    if (my_rank == 0) {
        fclose(outfile);
    }
    MPI_Type_free(&ctype);
    MPI_Type_free(&cftype);
    MPI_Op_free(&cSum);
    MPI_Op_free(&cfSum);
    MPI_Finalize();
    return 0;
}
