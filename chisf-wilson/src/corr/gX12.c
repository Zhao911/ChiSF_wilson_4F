#include "wilson_internal.h"
#include <stdio.h>
#include <string.h>

static _gamma_ *bulk_workspace(size_t count) {
    _gamma_ *workspace = malloc(count * sizeof(*workspace));
    if (!workspace) {
        fprintf(stderr, "Wilson bulk contraction: workspace allocation failed\n");
        abort();
    }
    return workspace;
}
#define GX12_C

#include <stdlib.h>
#include <math.h>
#include <dinvert.h>
#include <alloc.h>
#include <qutils.h>
#include <spinflavour.h>
#include <vutils.h>
#include <gX12.h>

_complex_ gX12_tree(qdata dat, _gamma_ GX, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);

    z = Cscalar_product(
        gamma_trace4(Q5(dat.f2, dat.f1), prop_0[1][x0][dat.f1], GX, prop_0[x0][1][dat.f2]),
        0.5 * Nc);

    free(prop_0);
    return z;
}

_complex_ gX12_1ab(qdata dat, _gamma_ GX, int x0, int p, int my_rank) {

    int i, i1, j, k;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ z = {.re = 0, .im = 0};
    _complex_ tree = gX12_tree(dat, GX, x0);
    _vector_ q;
    for (i = i_start; i < i_end; i++) {
        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        z = Csum2(z, Cscalar_product(tree, 2 * (-1.0 / (2.0 * dat.L * dat.L * dat.L)) * C2r *
                                               Dp(q, dat, 0, 0, 0, 0)));
    }

    return z;
}

_complex_ gX12_2(qdata dat, _gamma_ GX, int x0, int p, int my_rank) {

    int i, i1, j, k;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ z = {.re = 0, .im = 0};
    _vector_ q;
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop);

    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);
        z = Csum2(z,
                  Cscalar_product(
                      gamma_trace2(Q5(dat.f2, dat.f1),
                                   Sf_GX_Sfp(dat, GX, 1, prop, x0, prop, 1, dat.f1, dat.f2)),
                      (1.0 * 0.5 * Nc) / (dat.L * dat.L * dat.L) * C2r * Dp(q, dat, 0, 0, 0, 0)));
    }
    free(prop);
    return z;
}

_complex_ gX12_3ab(qdata dat, _gamma_ GX, int x0, int p, int my_rank) {

    _vector_ q;
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                    za = Csum2(
                        za, Cscalar_product(
                                gamma_trace4(
                                    Q5(dat.f2, dat.f1),
                                    Sf_GX_Sfp(dat, GX, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2),
                                    Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                       dat, s0, t0, u0, 0),
                                    prop[t0][1][dat.f2]),
                                (-Crd) * (1.0 / (2.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, 0, u0, 0, 0)));

                    zb = Csum2(
                        zb, Cscalar_product(
                                gamma_trace4(
                                    Q5(dat.f2, dat.f1), prop[1][s0][dat.f1],
                                    Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                       dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                    Sf_GX_Sfp(dat, GX, t0, prop_0, x0, prop_0, 1, dat.f1, dat.f2)),
                                (-Crd) * ((-1.0) / (2.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, u0, 0, 0, 0)));
                }
            }
        }
    }

    free(prop_0);
    free(prop);
    return Csum2(za, zb);
}

_complex_ gX12_4ab(qdata dat, _gamma_ GX, int x0, int p, int my_rank) {

    _vector_ q;
    int i, i1, j, k, s0, t0, u0;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                    za = Csum2(
                        za,
                        Cscalar_product(
                            gamma_trace4(Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         Sf_GX_Sfp(dat, GX, t0, prop, x0, prop, 1, dat.f1, dat.f2)),
                            (-Crd) * ((1.0) / (2.0 * dat.L * dat.L * dat.L)) *
                                Dp(q, dat, 0, u0, 0, 0)));

                    zb = Csum2(
                        zb,
                        Cscalar_product(
                            gamma_trace4(Q5(dat.f2, dat.f1),
                                         Sf_GX_Sfp(dat, GX, 1, prop, x0, prop, s0, dat.f1, dat.f2),
                                         Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                            dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                         prop_0[t0][1][dat.f2]),
                            (-Crd) * ((-1.0) / (2.0 * dat.L * dat.L * dat.L)) *
                                Dp(q, dat, u0, 0, 0, 0)));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum2(za, zb);
}

_complex_ gX12_5ab(qdata dat, _gamma_ GX, int x0, int p, int my_rank) {
    const unsigned long long total = (unsigned long long)dat.L * dat.L * dat.L;
    const int start = xsf_work_start(total, p, my_rank);
    const int end = xsf_work_end(total, p, my_rank);
    const size_t count = (size_t)dat.L * 4 * dat.U;
    const _vector_ theta = dsv_product(dat.theta, 1.0 / dat.L);
    const _gamma_ Q = Q5(dat.f2, dat.f1);
    _complex_ z = {0, 0};
    if (start == end)
        return z;
    _gamma_(*prop_0)[dat.U][2], (*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    _gamma_ *outer = bulk_workspace(3 * (size_t)dat.U);
    _gamma_ *ba = outer, *bb = ba + dat.U, *cb = bb + dat.U;
    for (int s = 0; s < dat.U; ++s) {
        ba[s] = gamma_product(Q, Sf_GX_Sfp(dat, GX, 1, prop_0, x0, prop_0, s, dat.f1, dat.f2));
        bb[s] = gamma_product(Q, prop_0[1][s][dat.f1]);
        cb[s] = Sf_GX_Sfp(dat, GX, s, prop_0, x0, prop_0, 1, dat.f1, dat.f2);
    }
    _gamma_ *work = bulk_workspace(4 * count);
    _gamma_ *ea = work, *eb = ea + count, *ra = eb + count, *rb = ra + count;
    for (int i = start; i < end; ++i) {
        const int n1 = i % dat.L, n2 = (i / dat.L) % dat.L, n3 = i / (dat.L * dat.L);
        const _vector_ q = {2.0 * Pi * n1 / dat.L, 2.0 * Pi * n2 / dat.L, 2.0 * Pi * n3 / dat.L};
        const _vector_ qp = vector_sd(q, theta, 1);
        const _vector_ minus_q = dsv_product(q, -1.0);
        ChiSf_num(dat, n1, n2, n3, 1, prop);
        memset(work, 0, 4 * count * sizeof(*work));

        for (int s = 0; s < dat.U; ++s) {
            for (int t = ext_q(s, dat).xi; t <= ext_q(s, dat).xf; ++t) {
                for (int u = ext_g(s, dat).xi; u <= ext_g(s, dat).xf; ++u) {
                    for (int mu = 0; mu < 4; ++mu) {
                        const size_t base = ((size_t)u * 4 + mu) * dat.U;
                        const _gamma_ vp = Va(theta, dsv_product(qp, -1.0), q, dat, s, t, u, mu);
                        const _gamma_ vm =
                            Va(qp, dsv_product(theta, -1.0), minus_q, dat, s, t, u, mu);
                        const _gamma_ chain_a = gamma_product(ba[s], vp);
                        const _gamma_ chain_b = gamma_product(bb[s], vp);
                        for (int j = 0; j < dat.U; ++j) {
                            ea[base + j] =
                                gamma_sum(ea[base + j], gamma_product(chain_a, prop[t][j][dat.f2]));
                            eb[base + j] =
                                gamma_sum(eb[base + j], gamma_product(chain_b, prop[t][j][dat.f1]));
                        }
                        ra[base + s] =
                            gamma_sum(ra[base + s], gamma_product(vm, prop_0[t][1][dat.f2]));
                        rb[base + s] = gamma_sum(rb[base + s], gamma_product(vm, cb[t]));
                    }
                }
            }
        }
        for (int u = 0; u < dat.L; ++u) {
            for (int v = 0; v < dat.L; ++v) {
                for (int mu = 0; mu < 4; ++mu) {
                    {
                        const int nu = mu;
                        const double gluon = Dp(q, dat, v, u, nu, mu);
                        if (creal(gluon) == 0.0 && cimag(gluon) == 0.0)
                            continue;
                        _complex_ trace = {0, 0};

                        for (int j = (v > 0 ? v - 1 : 0); j <= v + 1; ++j) {
                            const size_t ia = ((size_t)u * 4 + mu) * dat.U + j;
                            const size_t ib = ((size_t)v * 4 + nu) * dat.U + j;
                            trace = Csum2(trace, Csum2(gamma_trace2(ea[ia], ra[ib]),
                                                       gamma_trace2(eb[ia], rb[ib])));
                        }
                        z = Csum2(z, Cscalar_product(trace, gluon));
                    }
                }
            }
        }
    }
    free(work);
    free(outer);
    free(prop_0);
    free(prop);
    return Cscalar_product(z, -0.5 * Crd / (dat.L * dat.L * dat.L));
}

_complex_ gX12_6ab(qdata dat, _gamma_ GX, int x0, int p, int my_rank) {

    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L * dat.U);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        s0 = (int)(i / (dat.L * dat.L * dat.L)) % dat.U;

        for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                za = Csum2(za, Cscalar_product(gamma_trace4(Q5(dat.f2, dat.f1),
                                                            Sf_GX_Sfp(dat, GX, 1, prop_0, x0,
                                                                      prop_0, s0, dat.f1, dat.f2),
                                                            sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                                            prop_0[t0][1][dat.f2]),
                                               0.5 * (-2.0 * Crd)));

                zb = Csum2(zb,
                           Cscalar_product(gamma_trace4(Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                                        sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                                        Sf_GX_Sfp(dat, GX, t0, prop_0, x0, prop_0,
                                                                  1, dat.f1, dat.f2)),
                                           0.5 * (-2.0 * Crd)));
            }
        }
    }
    free(prop_0);
    return Csum2(za, zb);
}

_complex_ gX12_7(qdata dat, _gamma_ GX, int x0, int p, int my_rank) {
    const unsigned long long total = (unsigned long long)dat.L * dat.L * dat.L;
    const int start = xsf_work_start(total, p, my_rank);
    const int end = xsf_work_end(total, p, my_rank);
    const size_t count = (size_t)dat.L * 4;
    const _vector_ theta = dsv_product(dat.theta, 1.0 / dat.L);
    const _gamma_ Q = Q5(dat.f2, dat.f1);
    _complex_ z = {0, 0};
    if (start == end)
        return z;
    _gamma_(*prop_0)[dat.U][2], (*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    _gamma_ *work = bulk_workspace(2 * count);
    _gamma_ *left = work, *right = left + count;
    for (int i = start; i < end; ++i) {
        const int n1 = i % dat.L, n2 = (i / dat.L) % dat.L, n3 = i / (dat.L * dat.L);
        const _vector_ q = {2.0 * Pi * n1 / dat.L, 2.0 * Pi * n2 / dat.L, 2.0 * Pi * n3 / dat.L};
        const _vector_ qp = vector_sd(q, theta, 1);
        const _vector_ minus_q = dsv_product(q, -1.0);
        ChiSf_num(dat, n1, n2, n3, 1, prop);
        memset(work, 0, 2 * count * sizeof(*work));

        for (int s = 0; s < dat.U; ++s) {
            for (int t = ext_q(s, dat).xi; t <= ext_q(s, dat).xf; ++t) {
                for (int u = ext_g(s, dat).xi; u <= ext_g(s, dat).xf; ++u) {
                    for (int mu = 0; mu < 4; ++mu) {
                        const size_t idx = (size_t)u * 4 + mu;
                        const _gamma_ vp = Va(theta, dsv_product(qp, -1.0), q, dat, s, t, u, mu);
                        const _gamma_ vm =
                            Va(qp, dsv_product(theta, -1.0), minus_q, dat, s, t, u, mu);
                        left[idx] = gamma_sum(left[idx], gamma_product3(prop_0[1][s][dat.f1], vp,
                                                                        prop[t][x0][dat.f1]));
                        right[idx] = gamma_sum(right[idx], gamma_product3(prop[x0][s][dat.f2], vm,
                                                                          prop_0[t][1][dat.f2]));
                    }
                }
            }
        }
        for (size_t idx = 0; idx < count; ++idx)
            left[idx] = gamma_product3(Q, left[idx], GX);
        for (int u = 0; u < dat.L; ++u) {
            for (int v = 0; v < dat.L; ++v) {
                for (int mu = 0; mu < 4; ++mu) {
                    {
                        const int nu = mu;
                        const double gluon = Dp(q, dat, v, u, nu, mu);
                        if (creal(gluon) == 0.0 && cimag(gluon) == 0.0)
                            continue;
                        z = Csum2(z, Cscalar_product(
                                         gamma_trace2(left[u * 4 + mu], right[v * 4 + nu]), gluon));
                    }
                }
            }
        }
    }
    free(work);
    free(prop_0);
    free(prop);
    return Cscalar_product(z, -0.5 * Crd / (dat.L * dat.L * dat.L));
}

_complex_ gX12_m0(qdata dat, _gamma_ GX, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    int s0;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (s0 = 0; s0 < dat.U; s0++) {
        z = Csum2(
            z, Cscalar_product(Csum2(gamma_trace5(GX, prop_0[x0][s0][dat.f2], prop_0[s0][1][dat.f2],
                                                  Q5(dat.f2, dat.f1), prop_0[1][x0][dat.f1]),
                                     gamma_trace5(GX, prop_0[x0][1][dat.f2], Q5(dat.f2, dat.f1),
                                                  prop_0[1][s0][dat.f1], prop_0[s0][x0][dat.f1])),
                               -0.5 * Nc));
    }
    free(prop_0);
    return z;
}

_complex_ gX12_zf(qdata dat, _gamma_ GX, int x0) {

    _complex_ z;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(Csum4(gamma_trace5(GX, prop_0[x0][0][dat.f2], prop_0[0][1][dat.f2],
                                           Q5(dat.f2, dat.f1), prop_0[1][x0][dat.f1]),
                              gamma_trace5(GX, prop_0[x0][dat.L][dat.f2], prop_0[dat.L][1][dat.f2],
                                           Q5(dat.f2, dat.f1), prop_0[1][x0][dat.f1]),
                              gamma_trace5(GX, prop_0[x0][1][dat.f2], Q5(dat.f2, dat.f1),
                                           prop_0[1][0][dat.f1], prop_0[0][x0][dat.f1]),
                              gamma_trace5(GX, prop_0[x0][1][dat.f2], Q5(dat.f2, dat.f1),
                                           prop_0[1][dat.L][dat.f1], prop_0[dat.L][x0][dat.f1])),
                        -0.5 * Nc);

    free(prop_0);
    return z;
}

_complex_ gX12_ds(qdata dat, _gamma_ GX, int x0) {

    _complex_ z;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(
        Csum4(gamma_trace6(GX, prop_0[x0][0][dat.f2], ADs(zero, dat), prop_0[0][1][dat.f2],
                           Q5(dat.f2, dat.f1), prop_0[1][x0][dat.f1]),
              gamma_trace6(GX, prop_0[x0][dat.L][dat.f2], ADs(zero, dat), prop_0[dat.L][1][dat.f2],
                           Q5(dat.f2, dat.f1), prop_0[1][x0][dat.f1]),
              gamma_trace6(GX, prop_0[x0][1][dat.f2], Q5(dat.f2, dat.f1), prop_0[1][0][dat.f1],
                           ADs(zero, dat), prop_0[0][x0][dat.f1]),
              gamma_trace6(GX, prop_0[x0][1][dat.f2], Q5(dat.f2, dat.f1), prop_0[1][dat.L][dat.f1],
                           ADs(zero, dat), prop_0[dat.L][x0][dat.f1])),
        -0.5 * Nc);

    free(prop_0);
    return z;
}
