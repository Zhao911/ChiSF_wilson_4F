#ifndef XSF_CURRENT_CONTRACT_H
#define XSF_CURRENT_CONTRACT_H

static _gamma_ current_matrix(int spatial, int dir, int component, _vector_ q) {
    if (!spatial)
        return component ? P().m : P().p;
    const double momentum = dir == 1 ? q.x : (dir == 2 ? q.y : q.z);
    const _complex_ phase = {cos(a * momentum), (component ? 1.0 : -1.0) * sin(a * momentum)};
    return Cscalar_gamma_product(component ? Pk(dir).m : Pk(dir).p, phase);
}

static _flavourC_ current_selfenergy(qdata dat, int x0, int p, int rank, int spatial) {
    const unsigned long long total = (unsigned long long)dat.L * dat.L * dat.L;
    const int start = xsf_work_start(total, p, rank), end = xsf_work_end(total, p, rank);
    _flavourC_ result = {0};
    if (start == end)
        return result;
    const int directions = spatial ? 3 : 1;
    _gamma_(*s0)[dat.U][2], (*sq)[dat.U][2];
    allocate2GF(dat, &s0);
    allocate2GF(dat, &sq);
    ChiSf_num(dat, 0, 0, 0, 1, s0);
    _gamma_ *work = wilson_contraction_workspace((size_t)8 * dat.L * dat.U);
    _gamma_(*left)[dat.U] = (void *)wilson_contraction_workspace((size_t)4 * directions * dat.U);
    _gamma_(*right)[dat.U] = (void *)wilson_contraction_workspace((size_t)4 * directions * dat.U);
    for (int w = 0; w < directions; ++w)
        for (int c = 0; c < 2; ++c) {
            const int xl = x0 + (!spatial && !c), xr = x0 + (!spatial && c);
            const _gamma_ Q = spatial ? Qk(dat.f2, dat.f1, w + 1) : Q5(dat.f2, dat.f1);
            const _gamma_ matrix = current_matrix(spatial, w + 1, c, (_vector_){0, 0, 0});
            const int slot = 4 * w + 2 * c;
            for (int s = 0; s < dat.U; ++s) {
                left[slot][s] = gamma_product4(Q, s0[1][xl][dat.f1], matrix, s0[xr][s][dat.f2]);
                right[slot][s] = s0[s][1][dat.f2];
                left[slot + 1][s] = gamma_product(Q, s0[1][s][dat.f1]);
                right[slot + 1][s] = gamma_product3(s0[s][xl][dat.f1], matrix, s0[xr][1][dat.f2]);
            }
        }
    _complex_ sum[2] = {{0, 0}, {0, 0}};
    for (int i = start; i < end; ++i) {
        const int ix = i % dat.L, iy = (i / dat.L) % dat.L, iz = i / (dat.L * dat.L);
        const _vector_ q = {2.0 * Pi * ix / dat.L, 2.0 * Pi * iy / dat.L, 2.0 * Pi * iz / dat.L};
        ChiSf_num(dat, ix, iy, iz, 1, sq);
        for (int w = 0; w < directions; ++w)
            for (int c = 0; c < 2; ++c)
                for (int leg = 0; leg < 2; ++leg) {
                    const int slot = 4 * w + 2 * c + leg;
                    sum[c] =
                        Csum2(sum[c], wilson_selfenergy_trace(dat, q, sq, leg ? dat.f1 : dat.f2,
                                                              left[slot], right[slot], work));
                }
    }
    free(right);
    free(left);
    free(work);
    free(sq);
    free(s0);
    const double factor = -Crd / (2.0 * directions * dat.L * dat.L * dat.L);
    result.u = Cscalar_product(sum[0], factor);
    result.d = Cscalar_product(sum[1], factor);
    return result;
}

static _flavourC_ current_exchange(qdata dat, int x0, int p, int rank, int spatial) {
    const unsigned long long total = (unsigned long long)dat.L * dat.L * dat.L;
    const int start = xsf_work_start(total, p, rank), end = xsf_work_end(total, p, rank);
    _flavourC_ result = {0};
    if (start == end)
        return result;
    const int directions = spatial ? 3 : 1;
    _gamma_(*s0)[dat.U][2], (*sq)[dat.U][2];
    allocate2GF(dat, &s0);
    allocate2GF(dat, &sq);
    ChiSf_num(dat, 0, 0, 0, 1, s0);
    _gamma_ *work = wilson_contraction_workspace((size_t)4 * dat.U + 8 * dat.L);
    _gamma_ *left1 = work, *right1 = left1 + dat.U, *left2 = right1 + dat.U,
            *right2 = left2 + dat.U;
    _gamma_ *chain1 = right2 + dat.U, *chain2 = chain1 + 4 * dat.L;
    _complex_ sum[2] = {{0, 0}, {0, 0}};
    for (int i = start; i < end; ++i) {
        const int ix = i % dat.L, iy = (i / dat.L) % dat.L, iz = i / (dat.L * dat.L);
        const _vector_ q = {2.0 * Pi * ix / dat.L, 2.0 * Pi * iy / dat.L, 2.0 * Pi * iz / dat.L};
        ChiSf_num(dat, ix, iy, iz, 1, sq);
        for (int w = 0; w < directions; ++w)
            for (int c = 0; c < 2; ++c) {

                const int xl = x0 + (!spatial && !c), xr = x0 + (!spatial && c);
                const _gamma_ Q = spatial ? Qk(dat.f2, dat.f1, w + 1) : Q5(dat.f2, dat.f1);
                const _gamma_ matrix = current_matrix(spatial, w + 1, c, q);
                for (int s = 0; s < dat.U; ++s) {
                    left1[s] = gamma_product(Q, s0[1][s][dat.f1]);
                    right1[s] = gamma_product(sq[s][xl][dat.f1], matrix);
                    left2[s] = sq[xr][s][dat.f2];
                    right2[s] = s0[s][1][dat.f2];
                }
                wilson_vertex_chain(dat, q, 1, left1, right1, chain1);
                wilson_vertex_chain(dat, q, 0, left2, right2, chain2);
                sum[c] = Csum2(sum[c], wilson_exchange_trace(dat, q, 1, chain1, chain2));
            }
    }
    free(work);
    free(sq);
    free(s0);
    const double factor = -Crd / (2.0 * directions * dat.L * dat.L * dat.L);
    result.u = Cscalar_product(sum[0], factor);
    result.d = Cscalar_product(sum[1], factor);
    return result;
}
#endif
