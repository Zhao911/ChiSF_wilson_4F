#define PCAC_C

#include <stdlib.h>
#include <math.h>
#include <alloc.h>
#include <qutils.h>
#include <spinflavour.h>
#include <vutils.h>
#include <pcac.h>
#include <stdio.h>

_gamma_ nGamma(void) {

    return gamma_product3(P().p, gamma5(), P().m);
}
_gamma_ Sn_G(_gamma_ *****Sn, int i, int j, int k, qdata dat, int t0, int x0, int s0) {
    (void)dat;

    return gamma_product3(Sn[i][j][k][t0 - 1][x0 - 1], gamma05(), Sn[i][j][k][x0 - 1][s0 - 1]);
}
_gamma_ Snf(_gamma_ *****Sn, int i, int j, int k, int x0, int y0) {

    return Sn[i][j][k][x0 - 1][y0 - 1];
}

double fnA_tree(_gamma_ *****Sn, int i, int j, int k, qdata dat, int x0) {
    (void)dat;

    return gamma_trace4(Sn[i][j][k][x0 - 1][0], nGamma(), Sn[i][j][k][0][x0 - 1], gamma05()).re *
           0.5 * Nc;
}

double fnP_tree(_gamma_ *****Sn, int i, int j, int k, qdata dat, int x0) {
    (void)dat;

    return gamma_trace4(Sn[i][j][k][x0 - 1][0], nGamma(), Sn[i][j][k][0][x0 - 1], gamma5()).re *
           0.5 * Nc;
}

double fnA_1ab(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int x0) {

    return 2 * fnA_tree(Sn, 0, 0, 0, dat, x0) * (-1.0 / (2.0 * dat.L * dat.L * dat.L)) * C2r *
           D[i][j][k][0][0][0];
}

double fnA_2(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int x0) {

    return fnA_tree(Sn, i, j, k, dat, x0) * (1.0 / (dat.L * dat.L * dat.L)) * C2r *
           D[i][j][k][0][0][0];
}

double fnA_3ab(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int x0, int s0,
               int t0, int u0) {

    double x = 0;
    _vector_ q;
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;

    x = gamma_trace4(nGamma(), Sn_G(Sn, 0, 0, 0, dat, 1, x0, s0),
                     Va(zero, dsv_product(q, -1.0), q, dat, s0, t0, u0, 0), Sn[i][j][k][t0 - 1][0])
            .re *
        (-Crd) * (1.0 / (2.0 * dat.L * dat.L * dat.L)) * D[i][j][k][0][u0][0];

    return 2.0 * x;
}

double fnA_4ab(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int x0, int s0,
               int t0, int u0) {

    double x = 0;
    _vector_ q;
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;

    x = gamma_trace4(nGamma(), Sn[0][0][0][0][s0 - 1],
                     Va(zero, dsv_product(q, -1.0), q, dat, s0, t0, u0, 0),
                     Sn_G(Sn, i, j, k, dat, t0, x0, 1))
            .re *
        (-Crd) * ((1.0) / (2.0 * dat.L * dat.L * dat.L)) * D[i][j][k][0][u0][0];

    return 2.0 * x;
}

_gamma_ nsigma1sf(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int s0, int t0,
                  int u0, int s01, int t01, int u01) {

    int mu;
    _gamma_ s;
    _vector_ q;
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;
    gamma_init(&s);

    for (mu = 0; mu < 4; mu++) {

        s = gamma_sum(s,
                      Dscalar_gamma_product(
                          gamma_product3(Va(zero, dsv_product(q, -1.0), q, dat, s0, t01, u0, mu),
                                         Sn[i][j][k][t01 - 1][s01 - 1],
                                         Va(q, zero, dsv_product(q, -1.0), dat, s01, t0, u01, mu)),
                          (1.0 / (dat.L * dat.L * dat.L)) * D[i][j][k][u01][u0][mu]));
    }

    return s;
}

_gamma_ nsigma2sf(double ******D, int i, int j, int k, qdata dat, int s0, int t0, int u0, int u01) {

    int mu;

    _gamma_ s;
    gamma_init(&s);
    _vector_ q;
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;

    for (mu = 0; mu < 4; mu++) {

        s = gamma_sum(s, Dscalar_gamma_product(
                             Vab(zero, zero, q, dsv_product(q, -1), dat, s0, t0, u0, u01, mu, mu),
                             ((-1.0) / (2.0 * dat.L * dat.L * dat.L)) * D[i][j][k][u01][u0][mu]));
    }

    return s;
}

double fnA_5ab(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int x0, int s0,
               int t0, int u0, int s01, int t01, int u01) {

    double x = 0;

    x = gamma_trace4(nGamma(), Sn_G(Sn, 0, 0, 0, dat, 1, x0, s0),
                     nsigma1sf(Sn, D, i, j, k, dat, s0, t0, u0, s01, t01, u01),
                     Sn[0][0][0][t0 - 1][0])
            .re *
        0.5 * (-Crd);

    return 2.0 * x;
}

double fnA_6ab(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int x0, int s0,
               int t0, int u0, int u01) {

    double x = 0;

    x = gamma_trace4(nGamma(), Sn_G(Sn, 0, 0, 0, dat, 1, x0, s0),
                     nsigma2sf(D, i, j, k, dat, s0, t0, u0, u01), Sn[0][0][0][t0 - 1][0])
            .re *
        0.5 * (-2 * Crd);

    return 2.0 * x;
}

_gamma_ nGamma1sf(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int x0, int s0,
                  int t0, int u0, int s01, int t01, int u01) {

    int mu;
    _gamma_ s;
    _vector_ q;
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;
    gamma_init(&s);

    for (mu = 0; mu < 4; mu++) {
        s = gamma_sum(s,
                      Dscalar_gamma_product(
                          gamma_product3(Va(zero, dsv_product(q, -1.0), q, dat, s0, t01, u0, mu),
                                         Sn_G(Sn, i, j, k, dat, t01, x0, s01),
                                         Va(q, zero, dsv_product(q, -1.0), dat, s01, t0, u01, mu)),
                          (1.0 / (dat.L * dat.L * dat.L)) * D[i][j][k][u01][u0][mu]));
    }

    return s;
}

double fnA_7(_gamma_ *****Sn, double ******D, int i, int j, int k, qdata dat, int x0, int s0,
             int t0, int u0, int s01, int t01, int u01) {

    double x = 0;

    x = gamma_trace4(nGamma(), Sn[0][0][0][0][s0 - 1],
                     nGamma1sf(Sn, D, i, j, k, dat, x0, s0, t0, u0, s01, t01, u01),
                     Sn[0][0][0][t0 - 1][0])
            .re *
        0.5 * (-Crd);

    return x;
}

double fnA12_m0(_gamma_ *****Sn, int x0, qdata dat, int s0) {
    (void)dat;

    double x = 0;

    x = -0.5 * Nc *
        (gamma_trace5(gamma05(), Sn[0][0][0][x0 - 1][s0 - 1], Sn[0][0][0][s0 - 1][0], nGamma(),
                      Sn[0][0][0][0][x0 - 1])
             .re +
         gamma_trace5(gamma05(), Sn[0][0][0][x0 - 1][0], nGamma(), Sn[0][0][0][0][s0 - 1],
                      Sn[0][0][0][s0 - 1][x0 - 1])
             .re);

    return x;
}

double nParallel_Sum_pcac(_gamma_ *****Sn, double ******D, int x0, qdata dat, int p, int my_rank) {

    int i, j, k, s0, t0, u0, s01, t01, u01;
    int n = ((unsigned long long)dat.L * dat.L * dat.L * dat.T * dat.T * dat.T * dat.T * dat.T *
             dat.T) /
            p;
    double *local_S = calloc(4, sizeof(double)), S;

    for (i = my_rank * n; i < (my_rank + 1) * n; i++) {

        j = (int)i / dat.L;
        k = (int)i / (dat.L * dat.L);
        s0 = (int)i / (dat.L * dat.L * dat.L);
        t0 = (int)i / (dat.L * dat.L * dat.L * dat.T);
        u0 = (int)i / (dat.L * dat.L * dat.L * dat.T * dat.T);
        s01 = (int)i / (dat.L * dat.L * dat.L * dat.T * dat.T * dat.T);
        t01 = (int)i / (dat.L * dat.L * dat.L * dat.T * dat.T * dat.T * dat.T);
        u01 = (int)i /
              ((unsigned long long)dat.L * dat.L * dat.L * dat.T * dat.T * dat.T * dat.T * dat.T);

        if (s0 == 0) {
            local_S[0] += 0.25 * (fnA_1ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 + 1) +
                                  fnA_2(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 + 1) -
                                  fnA_1ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 - 1) -
                                  fnA_2(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 - 1));
        }
        if (s01 == 0) {
            local_S[1] += 0.25 * (fnA_3ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 + 1,
                                          s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1) +
                                  fnA_4ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 + 1,
                                          s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1) -
                                  fnA_3ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 - 1,
                                          s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1) -
                                  fnA_4ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 - 1,
                                          s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1));
        }

        if (t01 == 0) {
            local_S[2] +=
                0.25 * (fnA_6ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 + 1, s0 % dat.T + 1,
                                t0 % dat.T + 1, u0 % dat.T + 1, s01 % dat.T + 1) -
                        fnA_6ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 - 1, s0 % dat.T + 1,
                                t0 % dat.T + 1, u0 % dat.T + 1, s01 % dat.T + 1));
        }

        local_S[3] += 0.25 * (fnA_5ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 + 1,
                                      s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1,
                                      s01 % dat.T + 1, t01 % dat.T + 1, u01 % dat.T + 1) -
                              fnA_5ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 - 1,
                                      s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1,
                                      s01 % dat.T + 1, t01 % dat.T + 1, u01 % dat.T + 1) +
                              fnA_7(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 + 1,
                                    s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1, s01 % dat.T + 1,
                                    t01 % dat.T + 1, u01 % dat.T + 1) -
                              fnA_7(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0 - 1,
                                    s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1, s01 % dat.T + 1,
                                    t01 % dat.T + 1, u01 % dat.T + 1));
    }

    S = local_S[0] + local_S[1] + local_S[2] + local_S[3];

    return S;
}

double nParallel_Sum_SF(_gamma_ *****Sn, double ******D, int x0, qdata dat, int p, int my_rank) {

    int i, j, k, s0, t0, u0, s01, t01, u01;
    int n = ((unsigned long long)dat.L * dat.L * dat.L * dat.T * dat.T * dat.T * dat.T * dat.T *
             dat.T) /
            p;
    double *local_S = calloc(4, sizeof(double)), S;

    for (i = my_rank * n; i < (my_rank + 1) * n; i++) {

        j = (int)i / dat.L;
        k = (int)i / (dat.L * dat.L);
        s0 = (int)i / (dat.L * dat.L * dat.L);
        t0 = (int)i / (dat.L * dat.L * dat.L * dat.T);
        u0 = (int)i / (dat.L * dat.L * dat.L * dat.T * dat.T);
        s01 = (int)i / (dat.L * dat.L * dat.L * dat.T * dat.T * dat.T);
        t01 = (int)i / (dat.L * dat.L * dat.L * dat.T * dat.T * dat.T * dat.T);
        u01 = (int)i /
              ((unsigned long long)dat.L * dat.L * dat.L * dat.T * dat.T * dat.T * dat.T * dat.T);

        if (s0 == 0) {
            local_S[0] += (fnA_1ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0) +
                           fnA_2(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0));
        }
        if (s01 == 0) {
            local_S[1] += (fnA_3ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0, s0 % dat.T + 1,
                                   t0 % dat.T + 1, u0 % dat.T + 1) +
                           fnA_4ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0, s0 % dat.T + 1,
                                   t0 % dat.T + 1, u0 % dat.T + 1));
        }

        if (t01 == 0) {
            local_S[2] += (fnA_6ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0, s0 % dat.T + 1,
                                   t0 % dat.T + 1, u0 % dat.T + 1, s01 % dat.T + 1));
        }

        local_S[3] += 0.25 * (fnA_5ab(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0,
                                      s0 % dat.T + 1, t0 % dat.T + 1, u0 % dat.T + 1,
                                      s01 % dat.T + 1, t01 % dat.T + 1, u01 % dat.T + 1) +
                              fnA_7(Sn, D, i % dat.L, j % dat.L, k % dat.L, dat, x0, s0 % dat.T + 1,
                                    t0 % dat.T + 1, u0 % dat.T + 1, s01 % dat.T + 1,
                                    t01 % dat.T + 1, u01 % dat.T + 1));
    }

    S = local_S[0] + local_S[1] + local_S[2] + local_S[3];

    return S;
}
