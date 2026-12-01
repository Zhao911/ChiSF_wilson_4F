#include "wilson_internal.h"
#include <stdio.h>
#include <string.h>

_gamma_ *wilson_contraction_workspace(size_t count) {
    _gamma_ *workspace = malloc(count * sizeof(*workspace));
    if (!workspace) {
        fprintf(stderr, "Wilson contraction: workspace allocation failed\n");
        abort();
    }
    return workspace;
}

_complex_ wilson_selfenergy_trace(qdata dat, _vector_ q, _gamma_ (*prop)[dat.U][2], int flavour,
                                  const _gamma_ *left, const _gamma_ *right, _gamma_ *workspace) {
    const size_t count = (size_t)dat.L * 4 * dat.U;
    _gamma_(*early)[4][dat.U] = (void *)workspace;
    _gamma_(*late)[4][dat.U] = (void *)(workspace + count);
    const _vector_ theta = dsv_product(dat.theta, 1.0 / dat.L);
    const _vector_ qp = vector_sd(theta, q, 1);
    const _vector_ minus_q = dsv_product(q, -1.0);
    memset(workspace, 0, 2 * count * sizeof(*workspace));

    for (int s = 0; s < dat.U; ++s)
        for (int t = ext_q(s, dat).xi; t <= ext_q(s, dat).xf; ++t)
            for (int u = ext_g(s, dat).xi; u <= ext_g(s, dat).xf; ++u)
                for (int mu = 0; mu < 4; ++mu) {
                    _gamma_ vp = Va(theta, dsv_product(qp, -1.0), q, dat, s, t, u, mu);
                    _gamma_ vm = Va(qp, dsv_product(theta, -1.0), minus_q, dat, s, t, u, mu);
                    _gamma_ prefix = gamma_product(left[s], vp);
                    for (int j = 0; j < dat.U; ++j)
                        early[u][mu][j] =
                            gamma_sum(early[u][mu][j], gamma_product(prefix, prop[t][j][flavour]));
                    late[u][mu][s] = gamma_sum(late[u][mu][s], gamma_product(vm, right[t]));
                }

    _complex_ sum = {0, 0};
    for (int u = 0; u < dat.L; ++u)
        for (int v = 0; v < dat.L; ++v)
            for (int mu = 0; mu < 4; ++mu) {
                const int nu = mu;
                double gluon = Dp(q, dat, v, u, nu, mu);
                if (gluon == 0.0)
                    continue;
                for (int j = v ? v - 1 : 0; j <= v + 1; ++j)
                    sum = Csum2(
                        sum, Cscalar_product(gamma_trace2(early[u][mu][j], late[v][nu][j]), gluon));
            }
    return sum;
}

void wilson_vertex_chain(qdata dat, _vector_ q, int plus, const _gamma_ *left, const _gamma_ *right,
                         _gamma_ *chain) {
    const _vector_ theta = dsv_product(dat.theta, 1.0 / dat.L);
    const _vector_ qp = vector_sd(theta, q, 1);
    memset(chain, 0, (size_t)dat.L * 4 * sizeof(*chain));
    for (int s = 0; s < dat.U; ++s)
        for (int t = ext_q(s, dat).xi; t <= ext_q(s, dat).xf; ++t)
            for (int u = ext_g(s, dat).xi; u <= ext_g(s, dat).xf; ++u)
                for (int mu = 0; mu < 4; ++mu) {
                    _gamma_ vertex = plus ? Va(theta, dsv_product(qp, -1.0), q, dat, s, t, u, mu)
                                          : Va(qp, dsv_product(theta, -1.0), dsv_product(q, -1.0),
                                               dat, s, t, u, mu);
                    chain[4 * u + mu] =
                        gamma_sum(chain[4 * u + mu], gamma_product3(left[s], vertex, right[t]));
                }
}

_complex_ wilson_exchange_trace(qdata dat, _vector_ q, int reverse, const _gamma_ *left,
                                const _gamma_ *right) {
    _complex_ sum = {0, 0};
    for (int u = 0; u < dat.L; ++u)
        for (int v = 0; v < dat.L; ++v)
            for (int mu = 0; mu < 4; ++mu) {
                const int nu = mu;

                double gluon = reverse ? Dp(q, dat, v, u, nu, mu) : Dp(q, dat, u, v, mu, nu);
                if (gluon != 0.0)
                    sum = Csum2(sum, Cscalar_product(
                                         gamma_trace2(left[4 * u + mu], right[4 * v + nu]), gluon));
            }
    return sum;
}

_complex_ wilson_four_selfenergy(qdata dat, int x0, int p, int rank, int crossed, int spatial) {
    const unsigned long long total = (unsigned long long)dat.L * dat.L * dat.L;
    const int start = xsf_work_start(total, p, rank), end = xsf_work_end(total, p, rank);
    if (start == end)
        return (_complex_){0, 0};
    _gamma_(*s0)[dat.U][2], (*sq)[dat.U][2];
    allocate2GF(dat, &s0);
    allocate2GF(dat, &sq);
    ChiSf_num(dat, 0, 0, 0, 1, s0);
    _gamma_ *workspace = wilson_contraction_workspace((size_t)8 * dat.L * dat.U);
    _gamma_(*left)[dat.U] = (void *)wilson_contraction_workspace((size_t)4 * dat.U);
    _gamma_(*right)[dat.U] = (void *)wilson_contraction_workspace((size_t)4 * dat.U);
    _gamma_ qu = spatial ? Qkp(dat.f2, dat.f1, dat.k_dir) : Q5p(dat.f2, dat.f1);
    _gamma_ ql = spatial ? Qk(dat.f4, dat.f3, dat.k_dir) : Q5(dat.f4, dat.f3);
    _gamma_ gu = fer4_struct(dat.corr_type).u, gd = fer4_struct(dat.corr_type).d;
    const int flavour[4] = {dat.f4, dat.f3, dat.f1, dat.f2};
    _complex_ weight[4] = {{1, 0}, {1, 0}, {1, 0}, {1, 0}};
    if (!crossed) {
        weight[0] = weight[1] = gamma_trace4(qu, s0[dat.T][x0][dat.f1], gu, s0[x0][dat.T][dat.f2]);
        weight[2] = weight[3] = gamma_trace4(ql, s0[1][x0][dat.f3], gd, s0[x0][1][dat.f4]);
    }

    for (int s = 0; s < dat.U; ++s) {
        if (!crossed) {
            left[0][s] = gamma_product4(ql, s0[1][x0][dat.f3], gd, s0[x0][s][dat.f4]);
            right[0][s] = s0[s][1][dat.f4];
            left[1][s] = gamma_product(ql, s0[1][s][dat.f3]);
            right[1][s] = gamma_product3(s0[s][x0][dat.f3], gd, s0[x0][1][dat.f4]);
            left[2][s] = gamma_product(qu, s0[dat.T][s][dat.f1]);
            right[2][s] = gamma_product3(s0[s][x0][dat.f1], gu, s0[x0][dat.T][dat.f2]);
            left[3][s] = gamma_product4(qu, s0[dat.T][x0][dat.f1], gu, s0[x0][s][dat.f2]);
            right[3][s] = s0[s][dat.T][dat.f2];
        } else {
            left[0][s] = gamma_product4(qu, s0[dat.T][x0][dat.f1], gu, s0[x0][s][dat.f4]);
            right[0][s] =
                gamma_product5(s0[s][1][dat.f4], ql, s0[1][x0][dat.f3], gd, s0[x0][dat.T][dat.f2]);
            left[1][s] = gamma_product6(qu, s0[dat.T][x0][dat.f1], gu, s0[x0][1][dat.f4], ql,
                                        s0[1][s][dat.f3]);
            right[1][s] = gamma_product3(s0[s][x0][dat.f3], gd, s0[x0][dat.T][dat.f2]);
            left[2][s] = gamma_product(qu, s0[dat.T][s][dat.f1]);
            right[2][s] = gamma_product7(s0[s][x0][dat.f1], gu, s0[x0][1][dat.f4], ql,
                                         s0[1][x0][dat.f3], gd, s0[x0][dat.T][dat.f2]);
            left[3][s] = gamma_product8(qu, s0[dat.T][x0][dat.f1], gu, s0[x0][1][dat.f4], ql,
                                        s0[1][x0][dat.f3], gd, s0[x0][s][dat.f2]);
            right[3][s] = s0[s][dat.T][dat.f2];
        }
    }
    _complex_ sum = {0, 0};
    for (int i = start; i < end; ++i) {
        int ix = i % dat.L, iy = (i / dat.L) % dat.L, iz = i / (dat.L * dat.L);
        _vector_ q = {2.0 * Pi * ix / dat.L, 2.0 * Pi * iy / dat.L, 2.0 * Pi * iz / dat.L};
        ChiSf_num(dat, ix, iy, iz, 1, sq);
        for (int term = 0; term < 4; ++term)
            sum = Csum2(sum, Cproduct(weight[term],
                                      wilson_selfenergy_trace(dat, q, sq, flavour[term], left[term],
                                                              right[term], workspace)));
    }
    free(right);
    free(left);
    free(workspace);
    free(sq);
    free(s0);
    return Cscalar_product(sum, (crossed ? Crd : -Crd * Nc) /
                                    ((spatial ? 3.0 : 1.0) * dat.L * dat.L * dat.L));
}

_complex_ wilson_four_exchange(qdata dat, int x0, int p, int rank, int crossed, int spatial,
                               int diagram) {
    const unsigned long long total = (unsigned long long)dat.L * dat.L * dat.L;
    const int start = xsf_work_start(total, p, rank), end = xsf_work_end(total, p, rank);
    if (start == end)
        return (_complex_){0, 0};
    _gamma_(*s0)[dat.U][2], (*sq)[dat.U][2], (*sn)[dat.U][2] = NULL;
    allocate2GF(dat, &s0);
    allocate2GF(dat, &sq);
    if (diagram == 13)
        allocate2GF(dat, &sn);
    ChiSf_num(dat, 0, 0, 0, 1, s0);
    _gamma_ *workspace = wilson_contraction_workspace((size_t)4 * dat.U + 8 * dat.L);
    _gamma_ *left1 = workspace, *right1 = left1 + dat.U;
    _gamma_ *left2 = right1 + dat.U, *right2 = left2 + dat.U;
    _gamma_ *chain1 = right2 + dat.U, *chain2 = chain1 + 4 * dat.L;
    _gamma_ qu = spatial ? Qkp(dat.f2, dat.f1, dat.k_dir) : Q5p(dat.f2, dat.f1);
    _gamma_ ql = spatial ? Qk(dat.f4, dat.f3, dat.k_dir) : Q5(dat.f4, dat.f3);
    _gamma_ gu = fer4_struct(dat.corr_type).u, gd = fer4_struct(dat.corr_type).d;
    _complex_ weight[2] = {{1, 0}, {1, 0}};
    if (!crossed) {
        weight[0] = gamma_trace4(qu, s0[dat.T][x0][dat.f1], gu, s0[x0][dat.T][dat.f2]);
        weight[1] = gamma_trace4(ql, s0[1][x0][dat.f3], gd, s0[x0][1][dat.f4]);
    }
    _complex_ sum = {0, 0};
    for (int i = start; i < end; ++i) {
        int ix = i % dat.L, iy = (i / dat.L) % dat.L, iz = i / (dat.L * dat.L);
        _vector_ q = {2.0 * Pi * ix / dat.L, 2.0 * Pi * iy / dat.L, 2.0 * Pi * iz / dat.L};
        ChiSf_num(dat, ix, iy, iz, 1, sq);
        if (diagram == 13)
            ChiSf_num(dat, ix, iy, iz, -1, sn);
        for (int term = 0; term < 2; ++term) {
            int plus1 = 1, plus2 = 0, reverse = 1;
            for (int s = 0; s < dat.U; ++s) {
                if (!crossed) {
                    int boundary = term ? dat.T : 1;
                    int fleft = term ? dat.f1 : dat.f3;
                    int fright = term ? dat.f2 : dat.f4;
                    _gamma_ boundary_op = term ? qu : ql, bulk_op = term ? gu : gd;
                    left1[s] = gamma_product(boundary_op, s0[boundary][s][fleft]);
                    right1[s] = gamma_product(sq[s][x0][fleft], bulk_op);
                    left2[s] = sq[x0][s][fright];
                    right2[s] = s0[s][boundary][fright];
                } else if (diagram == 12) {
                    if (!term) {
                        left1[s] = gamma_product(qu, s0[dat.T][s][dat.f1]);
                        right1[s] = gamma_product(sq[s][x0][dat.f1], gu);
                        left2[s] = sq[x0][s][dat.f4];
                        right2[s] = gamma_product5(s0[s][1][dat.f4], ql, s0[1][x0][dat.f3], gd,
                                                   s0[x0][dat.T][dat.f2]);
                    } else {
                        left1[s] = gamma_product6(qu, s0[dat.T][x0][dat.f1], gu, s0[x0][1][dat.f4],
                                                  ql, s0[1][s][dat.f3]);
                        right1[s] = gamma_product(sq[s][x0][dat.f3], gd);
                        left2[s] = sq[x0][s][dat.f2];
                        right2[s] = s0[s][dat.T][dat.f2];
                    }
                } else {
                    plus1 = term;
                    reverse = term;
                    if (!term) {
                        left1[s] = gamma_product4(qu, s0[dat.T][x0][dat.f1], gu, sq[x0][s][dat.f4]);
                        right1[s] = gamma_product(s0[s][1][dat.f4], ql);
                    } else {
                        left1[s] = gamma_product(qu, s0[dat.T][s][dat.f1]);
                        right1[s] = gamma_product4(sq[s][x0][dat.f1], gu, s0[x0][1][dat.f4], ql);
                    }
                    if (diagram == 13) {
                        plus2 = term;
                        if (!term) {
                            left2[s] = gamma_product3(s0[1][x0][dat.f3], gd, sn[x0][s][dat.f2]);
                            right2[s] = s0[s][dat.T][dat.f2];
                        } else {
                            left2[s] = s0[1][s][dat.f3];
                            right2[s] =
                                gamma_product3(sn[s][x0][dat.f3], gd, s0[x0][dat.T][dat.f2]);
                        }
                    } else {
                        plus2 = !term;
                        if (!term) {
                            left2[s] = s0[1][s][dat.f3];
                            right2[s] =
                                gamma_product3(sq[s][x0][dat.f3], gd, s0[x0][dat.T][dat.f2]);
                        } else {
                            left2[s] = gamma_product3(s0[1][x0][dat.f3], gd, sq[x0][s][dat.f2]);
                            right2[s] = s0[s][dat.T][dat.f2];
                        }
                    }
                }
            }
            wilson_vertex_chain(dat, q, plus1, left1, right1, chain1);
            wilson_vertex_chain(dat, diagram == 13 ? dsv_product(q, -1.0) : q, plus2, left2, right2,
                                chain2);
            sum = Csum2(sum, Cproduct(weight[term],
                                      wilson_exchange_trace(dat, q, reverse, chain1, chain2)));
        }
    }
    free(workspace);
    free(sn);
    free(sq);
    free(s0);
    double colour = !crossed ? -Crd * Nc : (diagram == 7 ? Crd : C2r * Nc);
    return Cscalar_product(sum, colour / ((spatial ? 3.0 : 1.0) * dat.L * dat.L * dat.L));
}
