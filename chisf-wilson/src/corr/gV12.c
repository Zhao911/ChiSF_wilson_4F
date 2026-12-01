#include "wilson_internal.h"
#include "../utils/current_contract.h"
#define BND2BULKV_C

#include <alloc.h>
#include <stdlib.h>
#include <math.h>
#include <dinvert.h>
#include <vutils.h>
#include <qutils.h>
#include <spinflavour.h>
#include <gV12.h>

_flavourC_ gV12_tree(qdata dat, int x0) {

    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    s.u = Cscalar_product(
        gamma_trace(gamma_product(Q5(dat.f2, dat.f1),
                                  Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u)),
        Nc / 2.0);
    s.d = Cscalar_product(
        gamma_trace(gamma_product(Q5(dat.f2, dat.f1),
                                  Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d)),
        Nc / 2.0);

    free(prop_0);
    return s;
}

_flavourC_ gV12_1ab(qdata dat, int x0, int p, int my_rank) {

    int i, i1, j, k;
    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        s.u = Csum2(s.u, Cscalar_product(
                             gamma_trace(gamma_product(
                                 Q5(dat.f2, dat.f1),
                                 Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u)),
                             -C2r * Nc * 0.5 / (dat.L * dat.L * dat.L) * Dp(q, dat, 0, 0, 0, 0)));

        s.d = Csum2(s.d, Cscalar_product(
                             gamma_trace(gamma_product(
                                 Q5(dat.f2, dat.f1),
                                 Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d)),
                             -C2r * Nc * 0.5 / (dat.L * dat.L * dat.L) * Dp(q, dat, 0, 0, 0, 0)));
    }
    free(prop_0);
    return s;
}

_flavourC_ gV12_2(qdata dat, int x0, int p, int my_rank) {

    int i, i1, j, k;
    _vector_ q;
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop);
    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        s.u = Csum2(
            s.u,
            Cscalar_product(
                gamma_trace(gamma_product(Q5(dat.f2, dat.f1),
                                          Sf_Ps_Sfp(dat, 1, prop, x0, prop, 1, dat.f1, dat.f2).u)),
                C2r * Nc * 0.5 / (dat.L * dat.L * dat.L) * Dp(q, dat, 0, 0, 0, 0)));

        s.d = Csum2(
            s.d,
            Cscalar_product(
                gamma_trace(gamma_product(Q5(dat.f2, dat.f1),
                                          Sf_Ps_Sfp(dat, 1, prop, x0, prop, 1, dat.f1, dat.f2).d)),
                C2r * Nc * 0.5 / (dat.L * dat.L * dat.L) * Dp(q, dat, 0, 0, 0, 0)));
    }
    free(prop);
    return s;
}

_flavourC_ gV12_3ab(qdata dat, int x0, int p, int my_rank) {

    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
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

                    s1.u = Csum2(
                        s1.u, Cscalar_product(
                                  gamma_trace(gamma_product4(
                                      Q5(dat.f2, dat.f1),
                                      Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2).u,
                                      Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                         dat, s0, t0, u0, 0),
                                      prop[t0][1][dat.f2])),
                                  -Crd / (2 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, u0, 0, 0)));

                    s1.d = Csum2(
                        s1.d, Cscalar_product(
                                  gamma_trace(gamma_product4(
                                      Q5(dat.f2, dat.f1),
                                      Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2).d,
                                      Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                         dat, s0, t0, u0, 0),
                                      prop[t0][1][dat.f2])),
                                  -Crd / (2 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, u0, 0, 0)));

                    s2.u = Csum2(
                        s2.u, Cscalar_product(
                                  gamma_trace(gamma_product4(
                                      Q5(dat.f2, dat.f1), prop[1][s0][dat.f1],
                                      Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                         dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                      Sf_Ps_Sfp(dat, t0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u)),
                                  Crd / (2 * dat.L * dat.L * dat.L) * Dp(q, dat, u0, 0, 0, 0)));

                    s2.d = Csum2(
                        s2.d, Cscalar_product(
                                  gamma_trace(gamma_product4(
                                      Q5(dat.f2, dat.f1), prop[1][s0][dat.f1],
                                      Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                         dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                      Sf_Ps_Sfp(dat, t0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d)),
                                  Crd / (2 * dat.L * dat.L * dat.L) * Dp(q, dat, u0, 0, 0, 0)));
                }
            }
        }
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    free(prop);
    return s3;
}

_flavourC_ gV12_4ab(qdata dat, int x0, int p, int my_rank) {

    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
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

                    s1.u = Csum2(s1.u,
                                 Cscalar_product(
                                     gamma_trace(gamma_product4(
                                         Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         Sf_Ps_Sfp(dat, t0, prop, x0, prop, 1, dat.f1, dat.f2).u)),
                                     Crd * (-1.0) / (2.0 * dat.L * dat.L * dat.L) *
                                         Dp(q, dat, u0, 0, 0, 0)));

                    s1.d = Csum2(s1.d,
                                 Cscalar_product(
                                     gamma_trace(gamma_product4(
                                         Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         Sf_Ps_Sfp(dat, t0, prop, x0, prop, 1, dat.f1, dat.f2).d)),
                                     Crd * (-1.0) / (2.0 * dat.L * dat.L * dat.L) *
                                         Dp(q, dat, u0, 0, 0, 0)));

                    s2.u = Csum2(
                        s2.u,
                        Cscalar_product(gamma_trace(gamma_product4(
                                            Q5(dat.f2, dat.f1),
                                            Sf_Ps_Sfp(dat, 1, prop, x0, prop, s0, dat.f1, dat.f2).u,
                                            Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                               dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                            prop_0[t0][1][dat.f2])),
                                        Crd * (1.0) / (2.0 * dat.L * dat.L * dat.L) *
                                            Dp(q, dat, 0, u0, 0, 0)));

                    s2.d = Csum2(
                        s2.d,
                        Cscalar_product(gamma_trace(gamma_product4(
                                            Q5(dat.f2, dat.f1),
                                            Sf_Ps_Sfp(dat, 1, prop, x0, prop, s0, dat.f1, dat.f2).d,
                                            Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                               dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                            prop_0[t0][1][dat.f2])),
                                        Crd * (1.0) / (2.0 * dat.L * dat.L * dat.L) *
                                            Dp(q, dat, 0, u0, 0, 0)));
                }
            }
        }
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    free(prop);
    return s3;
}

_flavourC_ gV12_5ab(qdata dat, int x0, int p, int my_rank) {
    return current_selfenergy(dat, x0, p, my_rank, 0);
}

_flavourC_ gV12_6ab(qdata dat, int x0, int p, int my_rank) {

    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    int i, i1, j, k, s0, t0, u0;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);

    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L * dat.U);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        s0 = (int)(i / (dat.L * dat.L * dat.L)) % dat.U;

        for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {

                s1.u = Csum2(s1.u,
                             Cscalar_product(
                                 gamma_trace(gamma_product4(
                                     Q5(dat.f2, dat.f1),
                                     Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2).u,
                                     sigma2(dat, i1, j, k, s0, t0, u0, u0), prop_0[t0][1][dat.f2])),
                                 -Crd));
                s1.d = Csum2(s1.d,
                             Cscalar_product(
                                 gamma_trace(gamma_product4(
                                     Q5(dat.f2, dat.f1),
                                     Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2).d,
                                     sigma2(dat, i1, j, k, s0, t0, u0, u0), prop_0[t0][1][dat.f2])),
                                 -Crd));
                s2.u = Csum2(s2.u,
                             Cscalar_product(
                                 gamma_trace(gamma_product4(
                                     Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                     sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                     Sf_Ps_Sfp(dat, t0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u)),
                                 -Crd));
                s2.d = Csum2(s2.d,
                             Cscalar_product(
                                 gamma_trace(gamma_product4(
                                     Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                     sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                     Sf_Ps_Sfp(dat, t0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d)),
                                 -Crd));
            }
        }
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    return s3;
}

_flavourC_ gV12_7(qdata dat, int x0, int p, int my_rank) {
    return current_exchange(dat, x0, p, my_rank, 0);
}

_flavourC_ gV12_8ab(qdata dat, int x0, int p, int my_rank) {
    int i, i1, j, k;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    _vector_ q;
    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        s.u = Csum2(
            s.u, Cscalar_product(
                     gamma_trace(
                         gamma_product(Q5(dat.f2, dat.f1),
                                       Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u)),
                     -C2r * Nc * 0.5 / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, x0, x0, 0, 0)));

        s.d = Csum2(
            s.d, Cscalar_product(
                     gamma_trace(
                         gamma_product(Q5(dat.f2, dat.f1),
                                       Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d)),
                     -C2r * Nc * 0.5 / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, x0, x0, 0, 0)));
    }
    free(prop_0);
    return s;
}

_flavourC_ gV12_9ab(qdata dat, int x0, int p, int my_rank) {
    int i, i1, j, k;
    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        s1.u = Csum2(
            s1.u, Cscalar_product(gamma_trace(gamma_product(
                                      Q5(dat.f2, dat.f1),
                                      Sf_Ps_Sfp(dat, 1, prop_0, x0, prop, 1, dat.f1, dat.f2).u)),
                                  -Crd / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, x0, 0, 0)));
        s1.d = Csum2(
            s1.d, Cscalar_product(gamma_trace(gamma_product(
                                      Q5(dat.f2, dat.f1),
                                      Sf_Ps_Sfp(dat, 1, prop_0, x0, prop, 1, dat.f1, dat.f2).d)),
                                  Crd / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, x0, 0, 0)));

        s2.u = Csum2(
            s2.u, Cscalar_product(gamma_trace(gamma_product(
                                      Q5(dat.f2, dat.f1),
                                      Sf_Ps_Sfp(dat, 1, prop, x0, prop_0, 1, dat.f1, dat.f2).u)),
                                  Crd / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, x0, 0, 0, 0)));
        s2.d = Csum2(
            s2.d, Cscalar_product(gamma_trace(gamma_product(
                                      Q5(dat.f2, dat.f1),
                                      Sf_Ps_Sfp(dat, 1, prop, x0, prop_0, 1, dat.f1, dat.f2).d)),
                                  -Crd / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, x0, 0, 0, 0)));
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    free(prop);
    return s3;
}

_flavourC_ gV12_10ab(qdata dat, int x0, int p, int my_rank) {

    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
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

                    s1.u = Csum2(
                        s1.u, Cscalar_product(
                                  gamma_trace(gamma_product4(
                                      Q5(dat.f2, dat.f1),
                                      Sf_Ps_Sfp(dat, 1, prop_0, x0, prop, s0, dat.f1, dat.f2).u,
                                      Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                         dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                      prop_0[t0][1][dat.f2])),
                                  -Crd / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, u0, x0, 0, 0)));

                    s1.d = Csum2(
                        s1.d, Cscalar_product(
                                  gamma_trace(gamma_product4(
                                      Q5(dat.f2, dat.f1),
                                      Sf_Ps_Sfp(dat, 1, prop_0, x0, prop, s0, dat.f1, dat.f2).d,
                                      Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                         dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                      prop_0[t0][1][dat.f2])),
                                  Crd / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, u0, x0, 0, 0)));

                    s2.u = Csum2(
                        s2.u, Cscalar_product(
                                  gamma_trace(gamma_product4(
                                      Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                      Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                         dat, s0, t0, u0, 0),
                                      Sf_Ps_Sfp(dat, t0, prop, x0, prop_0, 1, dat.f1, dat.f2).u)),
                                  -Crd / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, x0, u0, 0, 0)));

                    s2.d = Csum2(
                        s2.d, Cscalar_product(
                                  gamma_trace(gamma_product4(
                                      Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                      Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                         dat, s0, t0, u0, 0),
                                      Sf_Ps_Sfp(dat, t0, prop, x0, prop_0, 1, dat.f1, dat.f2).d)),
                                  Crd / (2.0 * dat.L * dat.L * dat.L) * Dp(q, dat, x0, u0, 0, 0)));
                }
            }
        }
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    free(prop);
    return s3;
}

_flavourC_ gV12_zf(qdata dat, int x0) {

    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    s.u = Cscalar_product(
        Csum4(
            gamma_trace(gamma_product3(Q5(dat.f2, dat.f1),
                                       Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 0, dat.f1, dat.f2).u,
                                       prop_0[0][1][dat.f2])),
            gamma_trace(gamma_product3(
                Q5(dat.f2, dat.f1), Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, dat.L, dat.f1, dat.f2).u,
                prop_0[dat.L][1][dat.f2])),
            gamma_trace(gamma_product3(Q5(dat.f2, dat.f1), prop_0[1][0][dat.f1],
                                       Sf_Ps_Sfp(dat, 0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u)),
            gamma_trace(
                gamma_product3(Q5(dat.f2, dat.f1), prop_0[1][dat.L][dat.f1],
                               Sf_Ps_Sfp(dat, dat.L, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u))),
        -Nc / 2.0);
    s.d = Cscalar_product(
        Csum4(
            gamma_trace(gamma_product3(Q5(dat.f2, dat.f1),
                                       Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 0, dat.f1, dat.f2).d,
                                       prop_0[0][1][dat.f2])),
            gamma_trace(gamma_product3(
                Q5(dat.f2, dat.f1), Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, dat.L, dat.f1, dat.f2).d,
                prop_0[dat.L][1][dat.f2])),
            gamma_trace(gamma_product3(Q5(dat.f2, dat.f1), prop_0[1][0][dat.f1],
                                       Sf_Ps_Sfp(dat, 0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d)),
            gamma_trace(
                gamma_product3(Q5(dat.f2, dat.f1), prop_0[1][dat.L][dat.f1],
                               Sf_Ps_Sfp(dat, dat.L, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d))),
        -Nc / 2.0);
    free(prop_0);
    return s;
}

_flavourC_ gV12_ds(qdata dat, int x0) {

    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    ;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    s.u = Cscalar_product(
        Csum4(
            gamma_trace(gamma_product4(Q5(dat.f2, dat.f1),
                                       Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 0, dat.f1, dat.f2).u,
                                       ADs(zero, dat), prop_0[0][1][dat.f2])),
            gamma_trace(gamma_product4(
                Q5(dat.f2, dat.f1), Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, dat.L, dat.f1, dat.f2).u,
                ADs(zero, dat), prop_0[dat.L][1][dat.f2])),
            gamma_trace(gamma_product4(Q5(dat.f2, dat.f1), prop_0[1][0][dat.f1], ADs(zero, dat),
                                       Sf_Ps_Sfp(dat, 0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u)),
            gamma_trace(
                gamma_product4(Q5(dat.f2, dat.f1), prop_0[1][dat.L][dat.f1], ADs(zero, dat),
                               Sf_Ps_Sfp(dat, dat.L, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u))),
        -Nc / 2.0);
    s.d = Cscalar_product(
        Csum4(
            gamma_trace(gamma_product4(Q5(dat.f2, dat.f1),
                                       Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, 0, dat.f1, dat.f2).d,
                                       ADs(zero, dat), prop_0[0][1][dat.f2])),
            gamma_trace(gamma_product4(
                Q5(dat.f2, dat.f1), Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, dat.L, dat.f1, dat.f2).d,
                ADs(zero, dat), prop_0[dat.L][1][dat.f2])),
            gamma_trace(gamma_product4(Q5(dat.f2, dat.f1), prop_0[1][0][dat.f1], ADs(zero, dat),
                                       Sf_Ps_Sfp(dat, 0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d)),
            gamma_trace(
                gamma_product4(Q5(dat.f2, dat.f1), prop_0[1][dat.L][dat.f1], ADs(zero, dat),
                               Sf_Ps_Sfp(dat, dat.L, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d))),
        -Nc / 2.0);
    free(prop_0);
    return s;
}

_flavourC_ gV12_m0(qdata dat, int x0) {

    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int s0;

    for (s0 = 0; s0 < dat.U; s0++) {

        s.u =
            Csum2(s.u, Cscalar_product(
                           Csum2(gamma_trace(gamma_product3(
                                     Q5(dat.f2, dat.f1),
                                     Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2).u,
                                     prop_0[s0][1][dat.f2])),
                                 gamma_trace(gamma_product3(
                                     Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                     Sf_Ps_Sfp(dat, s0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).u))),
                           -Nc / 2.0));
        s.d =
            Csum2(s.d, Cscalar_product(
                           Csum2(gamma_trace(gamma_product3(
                                     Q5(dat.f2, dat.f1),
                                     Sf_Ps_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2).d,
                                     prop_0[s0][1][dat.f2])),
                                 gamma_trace(gamma_product3(
                                     Q5(dat.f2, dat.f1), prop_0[1][s0][dat.f1],
                                     Sf_Ps_Sfp(dat, s0, prop_0, x0, prop_0, 1, dat.f1, dat.f2).d))),
                           -Nc / 2.0));
    }
    free(prop_0);
    return s;
}

_flavourC_ lV12_tree(qdata dat, int x0) {

    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);

    for (int dir = 1; dir < 4; dir++) {
        s.u = Csum2(
            s.u,
            Cscalar_product(
                gamma_trace(gamma_product(
                    Qk(dat.f2, dat.f1, dir),
                    Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).u)),
                Nc / 6.0));
        s.d = Csum2(
            s.d,
            Cscalar_product(
                gamma_trace(gamma_product(
                    Qk(dat.f2, dat.f1, dir),
                    Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).d)),
                Nc / 6.0));
    }
    free(prop_0);
    return s;
}

_flavourC_ lV12_1ab(qdata dat, int x0, int p, int my_rank) {

    int i, i1, j, k;
    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;
        for (int dir = 1; dir < 4; dir++) {
            s.u = Csum2(
                s.u,
                Cscalar_product(
                    gamma_trace(gamma_product(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).u)),
                    -C2r * Nc / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, 0, 0, 0)));

            s.d = Csum2(
                s.d,
                Cscalar_product(
                    gamma_trace(gamma_product(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).d)),
                    -C2r * Nc / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, 0, 0, 0)));
        }
    }
    free(prop_0);
    return s;
}

_flavourC_ lV12_2(qdata dat, int x0, int p, int my_rank) {

    int i, i1, j, k;
    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _vector_ q;
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (int dir = 1; dir < 4; dir++) {
            s.u = Csum2(
                s.u,
                Cscalar_product(
                    gamma_trace(gamma_product(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop, x0, prop, 1, dat.f1, dat.f2, i1, j, k, dir).u)),
                    (Nc * C2r) / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, 0, 0, 0)));

            s.d = Csum2(
                s.d,
                Cscalar_product(
                    gamma_trace(gamma_product(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop, x0, prop, 1, dat.f1, dat.f2, i1, j, k, dir).d)),
                    (Nc * C2r) / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, 0, 0, 0)));
        }
    }
    free(prop);
    return s;
}

_flavourC_ lV12_3ab(qdata dat, int x0, int p, int my_rank) {
    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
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
                    for (int dir = 1; dir < 4; dir++) {
                        s1.u = Csum2(
                            s1.u,
                            Cscalar_product(
                                gamma_trace(gamma_product4(
                                    Qk(dat.f2, dat.f1, dir),
                                    Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2, 0, 0,
                                               0, dir)
                                        .u,
                                    Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                       dat, s0, t0, u0, 0),
                                    prop[t0][1][dat.f2])),
                                -Crd / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, u0, 0, 0)));

                        s1.d = Csum2(
                            s1.d,
                            Cscalar_product(
                                gamma_trace(gamma_product4(
                                    Qk(dat.f2, dat.f1, dir),
                                    Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2, 0, 0,
                                               0, dir)
                                        .d,
                                    Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                       dat, s0, t0, u0, 0),
                                    prop[t0][1][dat.f2])),
                                -Crd / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, u0, 0, 0)));

                        s2.u = Csum2(
                            s2.u,
                            Cscalar_product(
                                gamma_trace(gamma_product4(
                                    Qk(dat.f2, dat.f1, dir), prop[1][s0][dat.f1],
                                    Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                       dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                    Sf_Pks_Sfp(dat, t0, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0,
                                               0, dir)
                                        .u)),
                                Crd / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, u0, 0, 0, 0)));

                        s2.d = Csum2(
                            s2.d,
                            Cscalar_product(
                                gamma_trace(gamma_product4(
                                    Qk(dat.f2, dat.f1, dir), prop[1][s0][dat.f1],
                                    Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                       dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                    Sf_Pks_Sfp(dat, t0, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0,
                                               0, dir)
                                        .d)),
                                Crd / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, u0, 0, 0, 0)));
                    }
                }
            }
        }
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    free(prop);
    return s3;
}

_flavourC_ lV12_4ab(qdata dat, int x0, int p, int my_rank) {

    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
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

                    for (int dir = 1; dir < 4; dir++) {
                        s1.u = Csum2(
                            s1.u,
                            Cscalar_product(
                                gamma_trace(gamma_product4(
                                    Qk(dat.f2, dat.f1, dir), prop_0[1][s0][dat.f1],
                                    Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                       dat, s0, t0, u0, 0),
                                    Sf_Pks_Sfp(dat, t0, prop, x0, prop, 1, dat.f1, dat.f2, i1, j, k,
                                               dir)
                                        .u)),
                                -Crd / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, u0, 0, 0, 0)));
                        s1.d = Csum2(
                            s1.d,
                            Cscalar_product(
                                gamma_trace(gamma_product4(
                                    Qk(dat.f2, dat.f1, dir), prop_0[1][s0][dat.f1],
                                    Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                       dat, s0, t0, u0, 0),
                                    Sf_Pks_Sfp(dat, t0, prop, x0, prop, 1, dat.f1, dat.f2, i1, j, k,
                                               dir)
                                        .d)),
                                -Crd / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, u0, 0, 0, 0)));

                        s2.u = Csum2(
                            s2.u,
                            Cscalar_product(
                                gamma_trace(gamma_product4(
                                    Qk(dat.f2, dat.f1, dir),
                                    Sf_Pks_Sfp(dat, 1, prop, x0, prop, s0, dat.f1, dat.f2, i1, j, k,
                                               dir)
                                        .u,
                                    Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                       dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                    prop_0[t0][1][dat.f2])),
                                Crd / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, u0, 0, 0)));
                        s2.d = Csum2(
                            s2.d,
                            Cscalar_product(
                                gamma_trace(gamma_product4(
                                    Qk(dat.f2, dat.f1, dir),
                                    Sf_Pks_Sfp(dat, 1, prop, x0, prop, s0, dat.f1, dat.f2, i1, j, k,
                                               dir)
                                        .d,
                                    Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                       dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                    prop_0[t0][1][dat.f2])),
                                Crd / (6.0 * dat.L * dat.L * dat.L) * Dp(q, dat, 0, u0, 0, 0)));
                    }
                }
            }
        }
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    free(prop);
    return s3;
}

_flavourC_ lV12_5ab(qdata dat, int x0, int p, int my_rank) {
    return current_selfenergy(dat, x0, p, my_rank, 1);
}

_flavourC_ lV12_6ab(qdata dat, int x0, int p, int my_rank) {

    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L * dat.U);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;

        s0 = (int)(i / (dat.L * dat.L * dat.L)) % dat.U;

        for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {

                for (int dir = 1; dir < 4; dir++) {
                    s1.u =
                        Csum2(s1.u, Cscalar_product(gamma_trace(gamma_product4(
                                                        Qk(dat.f2, dat.f1, dir),
                                                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, s0,
                                                                   dat.f1, dat.f2, 0, 0, 0, dir)
                                                            .u,
                                                        sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                                        prop_0[t0][1][dat.f2])),
                                                    -(2.0 * Crd) / 6.0));
                    s1.d =
                        Csum2(s1.d, Cscalar_product(gamma_trace(gamma_product4(
                                                        Qk(dat.f2, dat.f1, dir),
                                                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, s0,
                                                                   dat.f1, dat.f2, 0, 0, 0, dir)
                                                            .d,
                                                        sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                                        prop_0[t0][1][dat.f2])),
                                                    -(2.0 * Crd) / 6.0));
                    s2.u = Csum2(s2.u,
                                 Cscalar_product(gamma_trace(gamma_product4(
                                                     Qk(dat.f2, dat.f1, dir), prop_0[1][s0][dat.f1],
                                                     sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                                     Sf_Pks_Sfp(dat, t0, prop_0, x0, prop_0, 1,
                                                                dat.f1, dat.f2, 0, 0, 0, dir)
                                                         .u)),
                                                 -(2.0 * Crd) / 6.0));
                    s2.d = Csum2(s2.d,
                                 Cscalar_product(gamma_trace(gamma_product4(
                                                     Qk(dat.f2, dat.f1, dir), prop_0[1][s0][dat.f1],
                                                     sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                                     Sf_Pks_Sfp(dat, t0, prop_0, x0, prop_0, 1,
                                                                dat.f1, dat.f2, 0, 0, 0, dir)
                                                         .d)),
                                                 -(2.0 * Crd) / 6.0));
                }
            }
        }
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    return s3;
}

_flavourC_ lV12_7(qdata dat, int x0, int p, int my_rank) {
    return current_exchange(dat, x0, p, my_rank, 1);
}

_flavourC_ lV12_8(qdata dat, int x0, int p, int my_rank) {
    int i, i1, j, k;
    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (int dir = 1; dir < 4; dir++) {
            s.u = Csum2(
                s.u,
                Cscalar_product(
                    gamma_trace(gamma_product(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).u)),
                    -(Nc * C2r) / (2.0 * 6.0 * dat.L * dat.L * dat.L) *
                        Dp(q, dat, x0, x0, dir, dir)));
            s.d = Csum2(
                s.d,
                Cscalar_product(
                    gamma_trace(gamma_product(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).d)),
                    -(Nc * C2r) / (2.0 * 6.0 * dat.L * dat.L * dat.L) *
                        Dp(q, dat, x0, x0, dir, dir)));
        }
    }

    free(prop_0);
    return s;
}

_flavourC_ lV12_9ab(qdata dat, int x0, int p, int my_rank) {
    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    int i, i1, j, k;
    double temporal_factor = (double)dat.U;
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;
        _complex_ qp[3], qm[3];
        qp[0].re = cos(0.5 * a * q.x);
        qp[0].im = sin(0.5 * a * q.x);
        qp[1].re = cos(0.5 * a * q.y);
        qp[1].im = sin(0.5 * a * q.y);
        qp[2].re = cos(0.5 * a * q.z);
        qp[2].im = sin(0.5 * a * q.z);
        qm[0].re = cos(0.5 * a * q.x);
        qm[0].im = -sin(0.5 * a * q.x);
        qm[1].re = cos(0.5 * a * q.y);
        qm[1].im = -sin(0.5 * a * q.y);
        qm[2].re = cos(0.5 * a * q.z);
        qm[2].im = -sin(0.5 * a * q.z);

        for (int dir = 1; dir < 4; dir++) {

            s1.u = Csum2(s1.u, Cscalar_product(
                                   gamma_trace(gamma_product(
                                       Qk(dat.f2, dat.f1, dir),
                                       gamma_product3(prop_0[1][x0][dat.f1],
                                                      Cscalar_gamma_product(Pk(dir).p, qm[dir - 1]),
                                                      prop[x0][1][dat.f2]))),
                                   temporal_factor * C2r * Nc / (6.0 * dat.L * dat.L * dat.L) *
                                       Dp(q, dat, 0, x0, 0, dir)));
            s1.d = Csum2(s1.d, Cscalar_product(
                                   gamma_trace(gamma_product(
                                       Qk(dat.f2, dat.f1, dir),
                                       gamma_product3(prop_0[1][x0][dat.f1],
                                                      Cscalar_gamma_product(Pk(dir).m, qp[dir - 1]),
                                                      prop[x0][1][dat.f2]))),
                                   -temporal_factor * C2r * Nc / (6.0 * dat.L * dat.L * dat.L) *
                                       Dp(q, dat, 0, x0, 0, dir)));

            s2.u = Csum2(s2.u, Cscalar_product(
                                   gamma_trace(gamma_product(
                                       Qk(dat.f2, dat.f1, dir),
                                       gamma_product3(prop[1][x0][dat.f1],
                                                      Cscalar_gamma_product(Pk(dir).p, qm[dir - 1]),
                                                      prop_0[x0][1][dat.f2]))),
                                   temporal_factor * C2r * Nc / (6.0 * dat.L * dat.L * dat.L) *
                                       Dp(q, dat, x0, 0, dir, 0)));
            s2.d = Csum2(s2.d, Cscalar_product(
                                   gamma_trace(gamma_product(
                                       Qk(dat.f2, dat.f1, dir),
                                       gamma_product3(prop[1][x0][dat.f1],
                                                      Cscalar_gamma_product(Pk(dir).m, qp[dir - 1]),
                                                      prop_0[x0][1][dat.f2]))),
                                   -temporal_factor * C2r * Nc / (6.0 * dat.L * dat.L * dat.L) *
                                       Dp(q, dat, x0, 0, dir, 0)));
        }
    }
    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    free(prop);
    return s3;
}

_flavourC_ lV12_10ab(qdata dat, int x0, int p, int my_rank) {

    _flavourC_ s1 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s2 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _flavourC_ s3 = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;
        _complex_ qp[3] = {{qp[0].re = cos(0.5 * a * q.x), qp[0].im = sin(0.5 * a * q.x)},
                           {qp[1].re = cos(0.5 * a * q.y), qp[1].im = sin(0.5 * a * q.y)},
                           {qp[2].re = cos(0.5 * a * q.z), qp[2].im = sin(0.5 * a * q.z)}};
        _complex_ qm[3] = {{qm[0].re = cos(0.5 * a * q.x), qm[0].im = -sin(0.5 * a * q.x)},
                           {qm[1].re = cos(0.5 * a * q.y), qm[1].im = -sin(0.5 * a * q.y)},
                           {qm[2].re = cos(0.5 * a * q.z), qm[2].im = -sin(0.5 * a * q.z)}};

        for (s0 = 0; s0 < dat.U; s0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {

                    for (int dir = 1; dir < 4; dir++) {
                        s1.u = Csum2(
                            s1.u, Cscalar_product(
                                      gamma_trace(gamma_product6(
                                          Qk(dat.f2, dat.f1, dir), prop_0[1][x0][dat.f1],
                                          Cscalar_gamma_product(Pk(dir).p, qm[dir - 1]),
                                          prop[x0][s0][dat.f2],
                                          Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                             dsv_product(q, -1.0), dat, s0, t0, u0, dir),
                                          prop_0[t0][1][dat.f2])),
                                      -Crd / (6.0 * dat.L * dat.L * dat.L) *
                                          Dp(q, dat, u0, x0, dir, dir)));
                        s1.d = Csum2(
                            s1.d, Cscalar_product(
                                      gamma_trace(gamma_product6(
                                          Qk(dat.f2, dat.f1, dir), prop_0[1][x0][dat.f1],
                                          Cscalar_gamma_product(Pk(dir).m, qp[dir - 1]),
                                          prop[x0][s0][dat.f2],
                                          Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                             dsv_product(q, -1.0), dat, s0, t0, u0, dir),
                                          prop_0[t0][1][dat.f2])),
                                      Crd / (6.0 * dat.L * dat.L * dat.L) *
                                          Dp(q, dat, u0, x0, dir, dir)));

                        s2.u = Csum2(
                            s2.u, Cscalar_product(
                                      gamma_trace(gamma_product6(
                                          Qk(dat.f2, dat.f1, dir), prop_0[1][s0][dat.f1],
                                          Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                             q, dat, s0, t0, u0, dir),
                                          prop[s0][x0][dat.f1],
                                          Cscalar_gamma_product(Pk(dir).p, qm[dir - 1]),
                                          prop_0[x0][1][dat.f2])),
                                      -Crd / (6.0 * dat.L * dat.L * dat.L) *
                                          Dp(q, dat, x0, u0, dir, dir)));
                        s2.d = Csum2(
                            s2.d, Cscalar_product(
                                      gamma_trace(gamma_product6(
                                          Qk(dat.f2, dat.f1, dir), prop_0[1][s0][dat.f1],
                                          Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                             q, dat, s0, t0, u0, dir),
                                          prop[s0][x0][dat.f1],
                                          Cscalar_gamma_product(Pk(dir).m, qp[dir - 1]),
                                          prop_0[x0][1][dat.f2])),
                                      Crd / (6.0 * dat.L * dat.L * dat.L) *
                                          Dp(q, dat, x0, u0, dir, dir)));
                    }
                }
            }
        }
    }

    s3.u = Csum2(s1.u, s2.u);
    s3.d = Csum2(s1.d, s2.d);
    free(prop_0);
    free(prop);
    return s3;
}

_flavourC_ lV12_zf(qdata dat, int x0) {

    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);

    for (int dir = 1; dir < 4; dir++) {
        s.u = Csum2(
            s.u,
            Cscalar_product(
                Csum4(
                    gamma_trace(gamma_product3(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 0, dat.f1, dat.f2, 0, 0, 0, dir).u,
                        prop_0[0][1][dat.f2])),
                    gamma_trace(gamma_product3(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, dat.L, dat.f1, dat.f2, 0, 0, 0, dir)
                            .u,
                        prop_0[dat.L][1][dat.f2])),
                    gamma_trace(gamma_product3(
                        Qk(dat.f2, dat.f1, dir),
                        prop_0[1][0][dat.f1],
                        Sf_Pks_Sfp(dat, 0, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).u)),
                    gamma_trace(gamma_product3(
                        Qk(dat.f2, dat.f1, dir), prop_0[1][dat.L][dat.f1],
                        Sf_Pks_Sfp(dat, dat.L, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir)
                            .u))),
                -Nc / 6.0));
        s.d = Csum2(
            s.d,
            Cscalar_product(
                Csum4(
                    gamma_trace(gamma_product3(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 0, dat.f1, dat.f2, 0, 0, 0, dir).d,
                        prop_0[0][1][dat.f2])),
                    gamma_trace(gamma_product3(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, dat.L, dat.f1, dat.f2, 0, 0, 0, dir)
                            .d,
                        prop_0[dat.L][1][dat.f2])),
                    gamma_trace(gamma_product3(
                        Qk(dat.f2, dat.f1, dir),
                        prop_0[1][0][dat.f1],
                        Sf_Pks_Sfp(dat, 0, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).d)),
                    gamma_trace(gamma_product3(
                        Qk(dat.f2, dat.f1, dir), prop_0[1][dat.L][dat.f1],
                        Sf_Pks_Sfp(dat, dat.L, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir)
                            .d))),
                -Nc / 6.0));
    }
    free(prop_0);
    return s;
}

_flavourC_ lV12_ds(qdata dat, int x0) {

    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    ;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (int dir = 1; dir < 4; dir++) {
        s.u = Csum2(
            s.u,
            Cscalar_product(
                Csum4(
                    gamma_trace(gamma_product4(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 0, dat.f1, dat.f2, 0, 0, 0, dir).u,
                        ADs(zero, dat), prop_0[0][1][dat.f2])),
                    gamma_trace(gamma_product4(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, dat.L, dat.f1, dat.f2, 0, 0, 0, dir)
                            .u,
                        ADs(zero, dat), prop_0[dat.L][1][dat.f2])),
                    gamma_trace(gamma_product4(
                        Qk(dat.f2, dat.f1, dir),
                        prop_0[1][0][dat.f1], ADs(zero, dat),
                        Sf_Pks_Sfp(dat, 0, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).u)),
                    gamma_trace(gamma_product4(
                        Qk(dat.f2, dat.f1, dir), prop_0[1][dat.L][dat.f1], ADs(zero, dat),
                        Sf_Pks_Sfp(dat, dat.L, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir)
                            .u))),
                -Nc / 6.0));
        s.d = Csum2(
            s.d,
            Cscalar_product(
                Csum4(
                    gamma_trace(gamma_product4(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, 0, dat.f1, dat.f2, 0, 0, 0, dir).d,
                        ADs(zero, dat), prop_0[0][1][dat.f2])),
                    gamma_trace(gamma_product4(
                        Qk(dat.f2, dat.f1, dir),
                        Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, dat.L, dat.f1, dat.f2, 0, 0, 0, dir)
                            .d,
                        ADs(zero, dat), prop_0[dat.L][1][dat.f2])),
                    gamma_trace(gamma_product4(
                        Qk(dat.f2, dat.f1, dir),
                        prop_0[1][0][dat.f1], ADs(zero, dat),
                        Sf_Pks_Sfp(dat, 0, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir).d)),
                    gamma_trace(gamma_product4(
                        Qk(dat.f2, dat.f1, dir), prop_0[1][dat.L][dat.f1], ADs(zero, dat),
                        Sf_Pks_Sfp(dat, dat.L, prop_0, x0, prop_0, 1, dat.f1, dat.f2, 0, 0, 0, dir)
                            .d))),
                -Nc / 6.0));
    }
    free(prop_0);
    return s;
}

_flavourC_ lV12_m0(qdata dat, int x0) {

    _flavourC_ s = {.u.re = 0, .u.im = 0, .d.re = 0, .d.im = 0};
    int k;
    int s0;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (s0 = 0; s0 < dat.U; s0++) {

        for (k = 1; k < 4; k++) {
            s.u = Csum2(
                s.u,
                Cscalar_product(
                    Csum2(gamma_trace(gamma_product3(
                              Qk(dat.f2, dat.f1, k),
                              Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2, 0, 0, 0, k)
                                  .u,
                              prop_0[s0][1][dat.f2])),
                          gamma_trace(gamma_product3(Qk(dat.f2, dat.f1, k), prop_0[1][s0][dat.f1],
                                                     Sf_Pks_Sfp(dat, s0, prop_0, x0, prop_0, 1,
                                                                dat.f1, dat.f2, 0, 0, 0, k)
                                                         .u))),
                    -Nc / 6.0));
            s.d = Csum2(
                s.d,
                Cscalar_product(
                    Csum2(gamma_trace(gamma_product3(
                              Qk(dat.f2, dat.f1, k),
                              Sf_Pks_Sfp(dat, 1, prop_0, x0, prop_0, s0, dat.f1, dat.f2, 0, 0, 0, k)
                                  .d,
                              prop_0[s0][1][dat.f2])),
                          gamma_trace(gamma_product3(Qk(dat.f2, dat.f1, k), prop_0[1][s0][dat.f1],
                                                     Sf_Pks_Sfp(dat, s0, prop_0, x0, prop_0, 1,
                                                                dat.f1, dat.f2, 0, 0, 0, k)
                                                         .d))),
                    -Nc / 6.0));
        }
    }
    free(prop_0);
    return s;
}
