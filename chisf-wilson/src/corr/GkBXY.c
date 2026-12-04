#include "wilson_internal.h"
#define GkBXY_C

#include <stdlib.h>
#include <math.h>
#include <dinvert.h>
#include <alloc.h>
#include <qutils.h>
#include <spinflavour.h>
#include <vutils.h>
#include <gX12.h>
#include <GBXY.h>
#include <GAXY.h>
#include <GkBXY.h>
#include <GkAXY.h>

_complex_ GkB_XY_tree(qdata dat, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                     Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0,
                                               prop_0, 1, dat.f1, dat.f4),
                                     Qk(dat.f4, dat.f3, dat.k_dir),
                                     Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                               prop_0, dat.T, dat.f3, dat.f2)),
                        -Nc / 3.0);
    free(prop_0);
    return z;
}

_complex_ GkB_XY_1abcd(qdata dat, int x0, int p, int my_rank) {

    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k;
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
            z1, Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                             Qk(dat.f4, dat.f3, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                       x0, prop_0, dat.T, dat.f3, dat.f2)),
                                ((-1.0) * (-Nc) / (3.0 * dat.L * dat.L * dat.L)) * C2r *
                                    Dp(q, dat, 0, 0, 0, 0)));
        z2 = Csum2(
            z2, Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                             Qk(dat.f4, dat.f3, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                       x0, prop_0, dat.T, dat.f3, dat.f2)),
                                ((-1.0) * (-Nc) / (3.0 * dat.L * dat.L * dat.L)) * C2r *
                                    Dp(q, dat, dat.T, dat.T, 0, 0)));
    }
    free(prop_0);
    return Csum2(z1, z2);
}

_complex_ GkB_XY_2ab(qdata dat, int x0, int p, int my_rank) {

    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k;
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
                   Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                                Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                          prop_0, x0, prop, 1, dat.f1, dat.f4),
                                                Qk(dat.f4, dat.f3, dat.k_dir),
                                                Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                          prop, x0, prop_0, dat.T, dat.f3, dat.f2)),
                                   (-Nc * C2r) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                       Dp(q, dat, 0, 0, 0, 0)));

        z2 = Csum2(z2,
                   Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                                Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                          prop, x0, prop_0, 1, dat.f1, dat.f4),
                                                Qk(dat.f4, dat.f3, dat.k_dir),
                                                Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                          prop_0, x0, prop, dat.T, dat.f3, dat.f2)),
                                   (-Nc * C2r) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                       Dp(q, dat, dat.T, dat.T, 0, 0)));
    }
    free(prop_0);
    free(prop);
    return Csum2(z1, z2);
}

_complex_ GkB_XY_3abcd(qdata dat, int x0, int p, int my_rank) {

    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    _vector_ theta_l;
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

                    za = Csum2(za, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     prop_0, x0, prop_0, s0, dat.f1, dat.f4),
                                           Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                              q, dat, s0, t0, u0, 0),
                                           prop[t0][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                     x0, prop_0, dat.T, dat.f3, dat.f2)),
                                       (-Crd) * (-1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, 0, u0, 0, 0)));

                    zb = Csum2(zb, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                           Qk(dat.f4, dat.f3, dat.k_dir), prop[1][s0][dat.f3],
                                           Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, t0, prop_0,
                                                     x0, prop_0, dat.T, dat.f3, dat.f2)),
                                       (-Crd) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, 0, 0, 0)));

                    zc = Csum2(zc, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir), prop[dat.T][s0][dat.f1],
                                           Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, t0, prop_0,
                                                     x0, prop_0, 1, dat.f1, dat.f4),
                                           Qk(dat.f4, dat.f3, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                     x0, prop_0, dat.T, dat.f3, dat.f2)),
                                       (-Crd) * (-1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, dat.T, 0, 0)));
                    zd = Csum2(zd, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                           Qk(dat.f4, dat.f3, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                     x0, prop_0, s0, dat.f3, dat.f2),
                                           Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                              q, dat, s0, t0, u0, 0),
                                           prop[t0][dat.T][dat.f2]),
                                       (-Crd) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, dat.T, u0, 0, 0)));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum4(za, zb, zc, zd);
}

_complex_ GkB_XY_4abcd(qdata dat, int x0, int p, int my_rank) {

    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    _vector_ q;
    int i, i1, j, k, s0, t0, u0;
    _vector_ theta_l;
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
                    za = Csum2(za, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     prop_0, x0, prop, 1, dat.f1, dat.f4),
                                           Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][s0][dat.f3],
                                           Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                              q, dat, s0, t0, u0, 0),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, t0, prop,
                                                     x0, prop_0, dat.T, dat.f3, dat.f2)),
                                       (-Crd) * ((-1.0) / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, 0, u0, 0, 0)));

                    zb = Csum2(zb, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     prop_0, x0, prop, s0, dat.f1, dat.f4),
                                           Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                           prop_0[t0][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop, x0,
                                                     prop_0, dat.T, dat.f3, dat.f2)),
                                       (-Crd) * ((1.0) / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, 0, 0, 0)));
                    zc = Csum2(zc, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop,
                                                     x0, prop_0, 1, dat.f1, dat.f4),
                                           Qk(dat.f4, dat.f3, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                     x0, prop, s0, dat.f3, dat.f2),
                                           Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                           prop_0[t0][dat.T][dat.f2]),
                                       (-Crd) * ((-1.0) / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, dat.T, 0, 0)));
                    zd = Csum2(
                        zd,
                        Cscalar_product(
                            gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][s0][dat.f1],
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, t0, prop, x0,
                                                   prop_0, 1, dat.f1, dat.f4),
                                         Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                                   prop, dat.T, dat.f3, dat.f2)),
                            (-Crd) * ((1.0) / (3.0 * dat.L * dat.L * dat.L)) *
                                Dp(q, dat, dat.T, u0, 0, 0)));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum4(za, zb, zc, zd);
}

_complex_ GkB_XY_5abcd(qdata dat, int x0, int p, int my_rank) {
    return wilson_four_selfenergy(dat, x0, p, my_rank, 1, 1);
}

_complex_ GkB_XY_6abcd(qdata dat, int x0, int p, int my_rank) {
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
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

                za = Csum2(za,
                           Cscalar_product(
                               gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                      prop_0, x0, prop_0, s0, dat.f1, dat.f4),
                                            sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                            prop_0[t0][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                      x0, prop_0, dat.T, dat.f3, dat.f2)),
                               2.0 * Crd / 3.0));

                zb = Csum2(zb,
                           Cscalar_product(
                               gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                      prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                            Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][s0][dat.f3],
                                            sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                            Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, t0, prop_0,
                                                      x0, prop_0, dat.T, dat.f3, dat.f2)),
                               2.0 * Crd / 3.0));

                zc = Csum2(
                    zc, Cscalar_product(
                            gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][s0][dat.f1],
                                         sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, t0, prop_0,
                                                   x0, prop_0, 1, dat.f1, dat.f4),
                                         Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                                   prop_0, dat.T, dat.f3, dat.f2)),
                            2.0 * Crd / 3.0));

                zd = Csum2(zd, Cscalar_product(
                                   gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                                                Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                          prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                                Qk(dat.f4, dat.f3, dat.k_dir),
                                                Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                          prop_0, x0, prop_0, s0, dat.f3, dat.f2),
                                                sigma2(dat, i1, j, k, s0, t0, u0, u0),
                                                prop_0[t0][dat.T][dat.f2]),
                                   2.0 * Crd / 3.0));
            }
        }
    }
    free(prop_0);
    return Csum4(za, zb, zc, zd);
}

_complex_ GkB_XY_7ab(qdata dat, int x0, int p, int my_rank) {
    return wilson_four_exchange(dat, x0, p, my_rank, 1, 1, 7);
}

_complex_ GkB_XY_8ab(qdata dat, int x0, int p, int my_rank) {
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k;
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

        z1 = Csum2(
            z1, Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop, x0, prop, 1, dat.f1, dat.f4),
                                             Qk(dat.f4, dat.f3, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                       x0, prop_0, dat.T, dat.f3, dat.f2)),
                                (C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, 0, dat.T, 0, 0)));
        z2 = Csum2(z2,
                   Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                                Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                          prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                                Qk(dat.f4, dat.f3, dat.k_dir),
                                                Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1,
                                                          prop, x0, prop, dat.T, dat.f3, dat.f2)),
                                   (C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                       Dp(q, dat, dat.T, 0, 0, 0)));
    }
    free(prop_0);
    free(prop);
    return (Csum2(z1, z2));
}

_complex_ GkB_XY_9ab(qdata dat, int x0, int p, int my_rank) {

    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    _gamma_(*propn)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    allocate2GF(dat, &propn);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k;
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
        ChiSf_num(dat, i1, j, k, -1, propn);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        z1 = Csum2(
            z1, Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop, 1, dat.f1, dat.f4),
                                             Qk(dat.f4, dat.f3, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                       x0, propn, dat.T, dat.f3, dat.f2)),
                                (-C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L) *
                                               Dp(q, dat, 0, dat.T, 0, 0))));

        z2 = Csum2(
            z2, Cscalar_product(gamma_trace4(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop, x0, prop_0, 1, dat.f1, dat.f4),
                                             Qk(dat.f4, dat.f3, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, propn,
                                                       x0, prop_0, dat.T, dat.f3, dat.f2)),
                                (-C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L) *
                                               Dp(q, dat, 0, dat.T, 0, 0))));
    }
    free(prop_0);
    free(prop);
    free(propn);
    return (Csum2(z1, z2));
}

_complex_ GkB_XY_10abcd(qdata dat, int x0, int p, int my_rank) {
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
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _complex_ zc = {.re = 0, .im = 0}, zd = {.re = 0, .im = 0};
    _vector_ theta_l;
    theta_l = dsv_product(dat.theta, 1.0 / dat.L);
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
                            gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][s0][dat.f1],
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, t0, prop, x0,
                                                   prop, 1, dat.f1, dat.f4),
                                         Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                                   prop_0, dat.T, dat.f3, dat.f2)),
                            (C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                Dp(q, dat, 0, u0, 0, 0)));
                    zb = Csum2(zb, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                           Qk(dat.f4, dat.f3, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop, x0,
                                                     prop, s0, dat.f3, dat.f2),
                                           Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                           prop_0[t0][dat.T][dat.f2]),
                                       (C2r * Nc) * (-1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, 0, 0, 0)));
                    zc = Csum2(zc, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop,
                                                     x0, prop, s0, dat.f1, dat.f4),
                                           Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                           prop_0[t0][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                     x0, prop_0, dat.T, dat.f3, dat.f2)),
                                       (C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, dat.T, 0, 0)));
                    zd = Csum2(zd, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     prop_0, x0, prop_0, 1, dat.f1, dat.f4),
                                           Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][s0][dat.f3],
                                           Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                              q, dat, s0, t0, u0, 0),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, t0, prop,
                                                     x0, prop, dat.T, dat.f3, dat.f2)),
                                       (C2r * Nc) * (-1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, dat.T, u0, 0, 0)));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return (Csum4(za, zb, zc, zd));
}

_complex_ GkB_XY_11abcd(qdata dat, int x0, int p, int my_rank) {

    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    _gamma_(*propn)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    allocate2GF(dat, &propn);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _complex_ zc = {.re = 0, .im = 0}, zd = {.re = 0, .im = 0};
    _vector_ theta_l;
    theta_l = dsv_product(dat.theta, 1.0 / dat.L);

    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);
        ChiSf_num(dat, i1, j, k, -1, propn);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {

                    za = Csum2(
                        za, Cscalar_product(
                                gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                       prop_0, x0, prop, 1, dat.f1, dat.f4),
                                             Qk(dat.f4, dat.f3, dat.k_dir),
                                             Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                       x0, propn, s0, dat.f3, dat.f2),
                                             Va(vector_sd(dsv_product(q, -1.0), theta_l, 1),
                                                dsv_product(theta_l, -1.0), q, dat, s0, t0, u0, 0),
                                             prop_0[t0][dat.T][dat.f2]),
                                (C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, 0, u0, 0, 0)));
                    zb = Csum2(
                        zb,
                        Cscalar_product(
                            gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][s0][dat.f1],
                                         Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t0, u0, 0),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, t0, prop, x0,
                                                   prop_0, 1, dat.f1, dat.f4),
                                         Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, propn, x0,
                                                   prop_0, dat.T, dat.f3, dat.f2)),
                            (-C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                Dp(q, dat, 0, u0, 0, 0)));
                    zc = Csum2(zc, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     propn, x0, prop_0, 1, dat.f1, dat.f4),
                                           Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][s0][dat.f3],
                                           Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                              q, dat, s0, t0, u0, 0),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, t0, prop,
                                                     x0, prop_0, dat.T, dat.f3, dat.f2)),
                                       (C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, dat.T, 0, 0)));

                    zd = Csum2(zd, Cscalar_product(
                                       gamma_trace6(
                                           Qkp(dat.f2, dat.f1, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T,
                                                     prop_0, x0, prop, s0, dat.f1, dat.f4),
                                           Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                           prop_0[t0][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0,
                                                     x0, propn, dat.T, dat.f3, dat.f2)),
                                       (-C2r * Nc) * (1.0 / (3.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, dat.T, 0, 0)));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    free(propn);
    return (Csum4(za, zb, zc, zd));
}

_complex_ GkB_XY_12ab(qdata dat, int x0, int p, int my_rank) {
    return wilson_four_exchange(dat, x0, p, my_rank, 1, 1, 12);
}
_complex_ GkB_XY_13ab(qdata dat, int x0, int p, int my_rank) {
    return wilson_four_exchange(dat, x0, p, my_rank, 1, 1, 13);
}
_complex_ GkB_XY_m0(qdata dat, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    int s0;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);

    for (s0 = 0; s0 < dat.U; s0++) {
        z = Csum2(z,
                  Cscalar_product(
                      Csum4(gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][s0][dat.f1],
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, s0, prop_0,
                                                   x0, prop_0, 1, dat.f1, dat.f4),
                                         Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                                   prop_0, dat.T, dat.f3, dat.f2)),

                            gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0,
                                                   x0, prop_0, s0, dat.f1, dat.f4),
                                         prop_0[s0][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                                   prop_0, dat.T, dat.f3, dat.f2)),

                            gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0,
                                                   x0, prop_0, 1, dat.f1, dat.f4),
                                         Qk(dat.f4, dat.f3, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0,
                                                   prop_0, s0, dat.f3, dat.f2),
                                         prop_0[s0][dat.T][dat.f2]),

                            gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0,
                                                   x0, prop_0, 1, dat.f1, dat.f4),
                                         Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][s0][dat.f3],
                                         Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, s0, prop_0,
                                                   x0, prop_0, dat.T, dat.f3, dat.f2))),
                      Nc / 3.0));
    }
    free(prop_0);
    return z;
}

_complex_ GkB_XY_zf(qdata dat, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(
        Csum8(gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][0][dat.f1],
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, 0, prop_0, x0, prop_0, 1,
                                     dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][dat.L][dat.f1],
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.L, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     0, dat.f1, dat.f4),
                           prop_0[0][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     dat.L, dat.f1, dat.f4),
                           prop_0[dat.L][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][0][dat.f3],
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 0, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][dat.L][dat.f3],
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, dat.L, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0, 0,
                                     dat.f3, dat.f2),
                           prop_0[0][dat.T][dat.f2]),

              gamma_trace5(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.L, dat.f3, dat.f2),
                           prop_0[dat.L][dat.T][dat.f2])),
        Nc / 3.0);
    free(prop_0);
    return z;
}

_complex_ GkB_XY_ds(qdata dat, int x0) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(
        Csum8(gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][0][dat.f1], ADs(zero, dat),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, 0, prop_0, x0, prop_0, 1,
                                     dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir), prop_0[dat.T][dat.L][dat.f1],
                           ADs(zero, dat),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.L, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     0, dat.f1, dat.f4),
                           ADs(zero, dat), prop_0[0][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     dat.L, dat.f1, dat.f4),
                           ADs(zero, dat), prop_0[dat.L][1][dat.f4], Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][0][dat.f3], ADs(zero, dat),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 0, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir), prop_0[1][dat.L][dat.f3], ADs(zero, dat),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, dat.L, prop_0, x0, prop_0,
                                     dat.T, dat.f3, dat.f2)),

              gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0, 0,
                                     dat.f3, dat.f2),
                           ADs(zero, dat), prop_0[0][dat.T][dat.f2]),

              gamma_trace6(Qkp(dat.f2, dat.f1, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).u, dat.T, prop_0, x0, prop_0,
                                     1, dat.f1, dat.f4),
                           Qk(dat.f4, dat.f3, dat.k_dir),
                           Sf_GX_Sfp(dat, fer4_struct(dat.corr_type).d, 1, prop_0, x0, prop_0,
                                     dat.L, dat.f3, dat.f2),
                           ADs(zero, dat), prop_0[dat.L][dat.T][dat.f2])),
        Nc / 3.0);

    free(prop_0);
    return z;
}
