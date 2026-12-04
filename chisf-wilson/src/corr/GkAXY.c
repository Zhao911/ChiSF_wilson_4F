#include "wilson_internal.h"
#define GkAXY_C

#include <stdlib.h>
#include <math.h>
#include <dinvert.h>
#include <alloc.h>
#include <qutils.h>
#include <spinflavour.h>
#include <vutils.h>
#include <gX12.h>
#include <GkAXY.h>

_complex_ GkA_XY_tree(qdata dat, int x0) {
    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cproduct(Cscalar_product(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                        prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                 Nc * Nc / 3.0),
                 gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0, 1,
                                        dat.f3, dat.f4)));
    free(prop_0);
    return z;
}

_complex_ GkA_XY_1abcd(qdata dat, int x0, int p, int my_rank) {

    int i, i1, j, k;
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ z1 = {.re = 0, .im = 0};
    _complex_ z2 = {.re = 0, .im = 0};

    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        z1 = Csum2(
            z1,
            Cscalar_product(
                Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                      Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0,
                                                x0, prop_0, dat.T, dat.f1, dat.f2)),
                         gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                      Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                                prop_0, 1, dat.f3, dat.f4))),
                (-1.0 * Nc * Nc / (dat.L * dat.L * dat.L * 3.0)) * C2r * Dp(q, dat, 0, 0, 0, 0)));
        z2 = Csum2(z2,
                   Cscalar_product(
                       Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                       x0, prop_0, 1, dat.f3, dat.f4))),
                       (-1.0 * Nc * Nc / (dat.L * dat.L * dat.L * 3.0)) * C2r *
                           Dp(q, dat, dat.T, dat.T, 0, 0)));
    }
    free(prop_0);
    return Csum2(z1, z2);
}

_complex_ GkA_XY_2ab(qdata dat, int x0, int p, int my_rank) {

    int i, i1, j, k;
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ z1 = {.re = 0, .im = 0};
    _complex_ z2 = {.re = 0, .im = 0};

    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        z1 = Csum2(z1,
                   Cproduct(Cscalar_product(
                                gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                Nc * Nc * C2r * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, 0, 0, 0, 0)),
                            gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop, x0,
                                                   prop, 1, dat.f3, dat.f4))));

        z2 = Csum2(z2, Cproduct(Cscalar_product(
                                    gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                                 Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                           prop, x0, prop, dat.T, dat.f1, dat.f2)),
                                    Nc * Nc * C2r * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                        Dp(q, dat, dat.T, dat.T, 0, 0)),
                                gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                       x0, prop_0, 1, dat.f3, dat.f4))));
    }
    free(prop_0);
    free(prop);
    return Csum2(z1, z2);
}

_complex_ GkA_XY_3abcd(qdata dat, int x0, int p, int my_rank) {

    _vector_ q;
    int i, i1, j, k, s0, t0, u0;
    _vector_ theta_l;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _complex_ zc = {.re = 0, .im = 0}, zd = {.re = 0, .im = 0};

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
                        Cproduct(
                            Cscalar_product(
                                gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                (-Crd * Nc) * (1.0 / (dat.L * dat.L * dat.L * 3.0)) *
                                    Dp(q, dat, 0, u0, 0, 0)),
                            gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                                   prop_0, s0, dat.f3, dat.f4),
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         prop[t0][1][dat.f4])));

                    zb = Csum2(
                        zb,
                        Cproduct(
                            Cscalar_product(
                                gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                (-Crd * Nc) * (-1.0 / (dat.L * dat.L * dat.L * 3.0)) *
                                    Dp(q, dat, u0, 0, 0, 0)),
                            gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir), prop[1][s0][dat.f3],
                                         Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                            dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, t0, prop_0,
                                                   x0, prop_0, 1, dat.f3, dat.f4))));

                    zc = Csum2(
                        zc,
                        Cproduct(Cscalar_product(
                                     gamma_trace4(
                                         Qkp(dat.f2, dat.f1, dat.k_dir), prop[dat.T][s0][dat.f1],
                                         Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                            dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, t0, prop_0,
                                                   x0, prop_0, dat.T, dat.f1, dat.f2)),
                                     (-Crd * Nc) * (1.0 / (dat.L * dat.L * dat.L * 3.0)) *
                                         Dp(q, dat, u0, dat.T, 0, 0)),
                                 gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                        prop_0, x0, prop_0, 1, dat.f3, dat.f4))));

                    zd = Csum2(
                        zd,
                        Cproduct(Cscalar_product(
                                     gamma_trace4(
                                         Qkp(dat.f2, dat.f1, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0,
                                                   x0, prop_0, s0, dat.f1, dat.f2),
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         prop[t0][dat.T][dat.f2]),
                                     (-Crd * Nc) * (-1.0 / (dat.L * dat.L * dat.L * 3.0)) *
                                         Dp(q, dat, dat.T, u0, 0, 0)),
                                 gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                        prop_0, x0, prop_0, 1, dat.f3, dat.f4))));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum4(za, zb, zc, zd);
}

_complex_ GkA_XY_4abcd(qdata dat, int x0, int p, int my_rank) {

    _vector_ q;
    int i, i1, j, k, s0, t0, u0;
    _vector_ theta_l;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _complex_ zc = {.re = 0, .im = 0}, zd = {.re = 0, .im = 0};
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
                        Cproduct(
                            Cscalar_product(
                                gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                (-Crd * Nc) * ((1.0) / (3.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, 0, u0, 0, 0)),
                            gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][s0][dat.f3],
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, t0, prop, x0,
                                                   prop, 1, dat.f3, dat.f4))));

                    zb = Csum2(
                        zb,
                        Cproduct(
                            Cscalar_product(
                                gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                (-Crd * Nc) * ((-1.0) / (3.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, u0, 0, 0, 0)),
                            gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop, x0,
                                                   prop, s0, dat.f3, dat.f4),
                                         Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                            dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                         prop_0[t0][1][dat.f4])));
                    zc = Csum2(
                        zc,
                        Cproduct(Cscalar_product(
                                     gamma_trace4(
                                         Qkp(dat.f2, dat.f1, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop,
                                                   x0, prop, s0, dat.f1, dat.f2),
                                         Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                            dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                         prop_0[t0][dat.T][dat.f2]),
                                     (-Crd * Nc) * ((1.0) / (3.0 * dat.L * dat.L * dat.L)) *
                                         Dp(q, dat, u0, dat.T, 0, 0)),
                                 gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                        prop_0, x0, prop_0, 1, dat.f3, dat.f4))));
                    zd = Csum2(
                        zd,
                        Cproduct(Cscalar_product(
                                     gamma_trace4(
                                         Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][s0][dat.f1],
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, t0, prop, x0,
                                                   prop, dat.T, dat.f1, dat.f2)),
                                     (-Crd * Nc) * ((-1.0) / (3.0 * dat.L * dat.L * dat.L)) *
                                         Dp(q, dat, dat.T, u0, 0, 0)),
                                 gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                        prop_0, x0, prop_0, 1, dat.f3, dat.f4))));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum4(za, zb, zc, zd);
}

_complex_ GkA_XY_5abcd(qdata dat, int x0, int p, int my_rank) {
    return wilson_four_selfenergy(dat, x0, p, my_rank, 0, 1);
}

_complex_ GkA_XY_6abcd(qdata dat, int x0, int p, int my_rank) {

    int i, i1, j, k, s0, t0, u0;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L * dat.U);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _complex_ zc = {.re = 0, .im = 0}, zd = {.re = 0, .im = 0};
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        s0 = (int)(i / (dat.L * dat.L * dat.L)) % dat.U;

        for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {

                za = Csum2(
                    za,
                    Cproduct(Cscalar_product(
                                 gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                        prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                 (-2.0 * Crd * Nc / 3.0)),
                             gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir),
                                          Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                    x0, prop_0, s0, dat.f3, dat.f4),
                                          sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                          prop_0[t0][1][dat.f4])));

                zb = Csum2(
                    zb,
                    Cproduct(Cscalar_product(
                                 gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                        prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                                 (-2.0 * Crd * Nc / 3.0)),
                             gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][s0][dat.f3],
                                          sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                          Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, t0, prop_0,
                                                    x0, prop_0, 1, dat.f3, dat.f4))));

                zc = Csum2(
                    zc, Cproduct(Cscalar_product(
                                     gamma_trace4(
                                         Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][s0][dat.f1],
                                         sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, t0, prop_0,
                                                   x0, prop_0, dat.T, dat.f1, dat.f2)),
                                     (-2.0 * Crd * Nc / 3.0)),
                                 gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                        prop_0, x0, prop_0, 1, dat.f3, dat.f4))));

                zd = Csum2(
                    zd,
                    Cproduct(Cscalar_product(
                                 gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                              Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                        prop_0, x0, prop_0, s0, dat.f1, dat.f2),
                                              sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                              prop_0[t0][dat.T][dat.f2]),
                                 (-2.0 * Crd * Nc / 3.0)),
                             gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                          Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                    x0, prop_0, 1, dat.f3, dat.f4))));
            }
        }
    }
    free(prop_0);
    return Csum4(za, zb, zc, zd);
}

_complex_ GkA_XY_7ab(qdata dat, int x0, int p, int my_rank) {
    return wilson_four_exchange(dat, x0, p, my_rank, 0, 1, 7);
}

_complex_ GkA_XY_m0(qdata dat, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    int s0;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (s0 = 0; s0 < dat.U; s0++) {
        z = Csum2(
            z,
            Cscalar_product(
                Csum4(Cproduct(gamma_trace3(Qkp(dat.f2, dat.f1, dat.k_dir),
                                            prop_0[dat.T][s0][dat.f1],
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, s0, prop_0,
                                                      x0, prop_0, dat.T, dat.f1, dat.f2)),
                               gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                      x0, prop_0, 1, dat.f3, dat.f4))),
                      Cproduct(gamma_trace3(Qkp(dat.f2, dat.f1, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                      prop_0, x0, prop_0, s0, dat.f1, dat.f2),
                                            prop_0[s0][dat.T][dat.f2]),
                               gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                      x0, prop_0, 1, dat.f3, dat.f4))),
                      Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                      prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                               gamma_trace3(Qk(dat.f4, dat.f3, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                      x0, prop_0, s0, dat.f3, dat.f4),
                                            prop_0[s0][1][dat.f4])),
                      Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                      prop_0, x0, prop_0, dat.T, dat.f1, dat.f2)),
                               gamma_trace3(Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][s0][dat.f3],
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, s0, prop_0,
                                                      x0, prop_0, 1, dat.f3, dat.f4)))),
                (-Nc * Nc / 3.0)));
    }
    free(prop_0);
    return z;
}

_complex_ GkA_XY_zf(qdata dat, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(
        Csum8(Cproduct(gamma_trace3(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][0][dat.f1],
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, 0, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace3(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][dat.L][dat.f1],
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.L, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace3(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, 0, dat.f1, dat.f2),
                                    prop_0[0][dat.T][dat.f2]),
                       gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace3(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.L, dat.f1, dat.f2),
                                    prop_0[dat.L][dat.T][dat.f2]),
                       gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace3(Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][0][dat.f3],
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 0, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace3(Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][dat.L][dat.f3],
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, dat.L, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace3(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 0, dat.f3, dat.f4),
                                    prop_0[0][1][dat.f4])),

              Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace3(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, dat.L, dat.f3, dat.f4),
                                    prop_0[dat.L][1][dat.f4]))),
        -Nc * Nc / 3.0);
    free(prop_0);
    return z;
}

_complex_ GkA_XY_ds(qdata dat, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(
        Csum8(Cproduct(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][0][dat.f1],
                                    ADs(zero, dat),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, 0, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][dat.L][dat.f1],
                                    ADs(zero, dat),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.L, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, 0, dat.f1, dat.f2),
                                    ADs(zero, dat), prop_0[0][dat.T][dat.f2]),
                       gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.L, dat.f1, dat.f2),
                                    ADs(zero, dat), prop_0[dat.L][dat.T][dat.f2]),
                       gamma_trace2(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][0][dat.f3],
                                    ADs(zero, dat),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 0, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][dat.L][dat.f3],
                                    ADs(zero, dat),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, dat.L, prop_0, x0,
                                              prop_0, 1, dat.f3, dat.f4))),

              Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, 0, dat.f3, dat.f4),
                                    ADs(zero, dat), prop_0[0][1][dat.f4])),

              Cproduct(gamma_trace2(Qkp(dat.f2, dat.f1, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                              prop_0, dat.T, dat.f1, dat.f2)),
                       gamma_trace4(Qk(dat.f4, dat.f3, dat.k_dir),
                                    Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                              prop_0, dat.L, dat.f3, dat.f4),
                                    ADs(zero, dat), prop_0[dat.L][1][dat.f4]))),
        -Nc * Nc / 3.0);

    free(prop_0);
    return z;
}
