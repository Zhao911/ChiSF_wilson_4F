#include <math.h>
#include <stdio.h>
#include "g1bb.h"
#include "gV12.h"
#include "gX12.h"
#include "GAXY.h"
#include "GBXY.h"
#include "GkAXY.h"
#include "GkBXY.h"

static int checks, failures;
static double worst_derivative;

static void check(const char *label, _complex_ got, _complex_ want, double tol) {
    double error = hypot(got.re - want.re, got.im - want.im);
    checks++;
    if (!isfinite(error) || error > tol * fmax(1.0, hypot(want.re, want.im))) {
        failures++;
        printf("FAIL %s got=(%.16g,%.16g) expected=(%.16g,%.16g) error=%.3g\n", label, got.re,
               got.im, want.re, want.im, error);
    }
}

static _complex_ observable(qdata d, int family, int op) {
    typedef _complex_ (*four_fn)(qdata, int);
    four_fn four[4][4] = {{GA_XY_tree, GA_XY_m0, GA_XY_zf, GA_XY_ds},
                          {GB_XY_tree, GB_XY_m0, GB_XY_zf, GB_XY_ds},
                          {GkA_XY_tree, GkA_XY_m0, GkA_XY_zf, GkA_XY_ds},
                          {GkB_XY_tree, GkB_XY_m0, GkB_XY_zf, GkB_XY_ds}};
    int x = d.L / 2;
    if (family == 0) {
        _complex_ (*fn[])(qdata) = {g12_tree, g12_m0, g12_zf, g12_ds};
        return fn[op](d);
    }
    if (family == 1) {
        if (!op)
            return Csum3(l12_tree(d, 1), l12_tree(d, 2), l12_tree(d, 3));
        _complex_ (*fn[])(qdata) = {l12_m0, l12_zf, l12_ds};
        return fn[op - 1](d);
    }
    if (family == 2 || family == 3) {
        _flavourC_ (*fn[2][4])(qdata, int) = {{gV12_tree, gV12_m0, gV12_zf, gV12_ds},
                                              {lV12_tree, lV12_m0, lV12_zf, lV12_ds}};
        _flavourC_ v = fn[family - 2][op](d, x);
        return Cdiff2(v.u, v.d);
    }
    if (family == 4) {
        _complex_ (*fn[])(qdata, _gamma_, int) = {gX12_tree, gX12_m0, gX12_zf, gX12_ds};
        return fn[op](d, bil_type(d.bil), x);
    }
    return four[family - 5][op](d, x);
}

static qdata shift(qdata d, int op, double h) {
    if (op == 1)
        d.m += h;
    if (op == 2)
        d.zf += h;
    if (op == 3)
        d.ds += h;
    return d;
}

static void derivatives(qdata d, int family) {
    const double h = 1e-4;
    for (int op = 1; op <= 3; op++) {
        _complex_ left2 = observable(shift(d, op, -2 * h), family, 0);
        _complex_ b = observable(shift(d, op, -h), family, 0);
        _complex_ c = observable(shift(d, op, h), family, 0);
        _complex_ e = observable(shift(d, op, 2 * h), family, 0);
        _complex_ finite = {(left2.re - 8 * b.re + 8 * c.re - e.re) / (12 * h),
                            (left2.im - 8 * b.im + 8 * c.im - e.im) / (12 * h)};
        _complex_ insertion = observable(d, family, op);
        char label[160];
        snprintf(label, sizeof label,
                 "derivative L=%d theta=%.2f m=%.2f f=%d%d family=%d bil=%d corr=%d k=%d op=%d",
                 d.L, d.theta.x, d.m, d.f1, d.f2, family, d.bil, d.corr_type, d.k_dir, op);
        worst_derivative =
            fmax(worst_derivative, hypot(insertion.re - finite.re, insertion.im - finite.im));
        check(label, insertion, finite, 2e-7);
    }
}

static void current_checks(qdata d, int theta_index) {
    _flavourC_ (*fn[])(qdata, int, int, int) = {gV12_1ab, gV12_2, gV12_3ab, gV12_4ab, gV12_5ab,
                                                gV12_6ab, gV12_7, gV12_8ab, gV12_9ab, gV12_10ab};
    _complex_ sums[2] = {{0, 0}, {0, 0}};
    const double reference[] = {0.5172524111922998, 0.31657065058273337};
    _flavourC_ six = gV12_6ab(d, 2, 1, 0);
    _complex_ want = {0, reference[theta_index]};
    check("gVt_ud_6ab Fortran reference", Cdiff2(six.u, six.d), want, 5e-11);
    for (int np = 3; np <= 13; np += 10) {
        _complex_ sum = {0, 0};
        for (int rank = 0; rank < np; rank++) {
            _flavourC_ term = gV12_6ab(d, 2, np, rank);
            sum = Csum2(sum, Cdiff2(term.u, term.d));
        }
        check("gVt_ud_6ab uneven partition", sum, Cdiff2(six.u, six.d), 5e-12);
    }
    for (int x = 2; x <= 3; x++) {
        for (int n = 0; n < 10; n++) {
            _flavourC_ term = fn[n](d, x, 1, 0);
            sums[x - 2] = Csum2(sums[x - 2], Cdiff2(term.u, term.d));
        }
    }
    check("temporal current conservation x0=2 vs 3", sums[0], sums[1], 1e-9);
    printf("current theta=%.1f six_im=%.16g conservation_error=%.3g\n", d.theta.x,
           six.u.im - six.d.im, hypot(sums[0].re - sums[1].re, sums[0].im - sums[1].im));
}

int main(void) {
    const double params[][5] = {
        {0, 0, 1, 1, .5}, {.5, .01, 1, 1, .5}, {.25, -.02, .8, 1.1, .65}, {.75, .03, 1.2, .9, .35}};
    for (int L = 4; L <= 8; L += 4)
        for (int p = 0; p < 4; p++) {
            qdata d = {0};
            d.L = L;
            d.T = L - 1;
            d.U = L + 1;
            d.diag_g = 1;
            d.f3 = 0;
            d.f4 = 1;
            d.theta.x = d.theta.y = d.theta.z = params[p][0];
            d.m = params[p][1];
            d.csw = params[p][2];
            d.zf = params[p][3];
            d.ds = params[p][4];
            for (int f1 = 0; f1 < 2; f1++)
                for (int f2 = 0; f2 < 2; f2++) {
                    d.f1 = f1;
                    d.f2 = f2;
                    for (int family = 0; family < 4; family++)
                        derivatives(d, family);
                    for (d.bil = 1; d.bil <= 4; d.bil++)
                        derivatives(d, 4);
                }
            d.f1 = 0;
            d.f2 = 0;
            for (d.corr_type = 1; d.corr_type <= 16; d.corr_type++) {
                derivatives(d, 5);
                derivatives(d, 6);
                for (d.k_dir = 1; d.k_dir <= 3; d.k_dir++) {
                    derivatives(d, 7);
                    derivatives(d, 8);
                }
            }
        }
    for (int t = 0; t < 2; t++) {
        qdata d = {0};
        d.L = 4;
        d.T = 3;
        d.U = 5;
        d.f2 = 1;
        d.csw = 1;
        d.zf = 1;
        d.ds = .5;
        d.diag_g = 1;
        d.theta.x = d.theta.y = d.theta.z = t * .5;
        current_checks(d, t);
    }
    printf("checks=%d failures=%d max_derivative_absolute_error=%.3g\n", checks, failures,
           worst_derivative);
    return failures ? 1 : 0;
}
