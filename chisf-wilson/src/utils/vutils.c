#define VUTILS_C
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <vutils.h>
#include <qutils.h>

void ChiSf_num(qdata dat, int, int, int, int, _gamma_ (*prop)[dat.U][2]);

_vector_ vector_sd(_vector_ b, _vector_ c, int s) {

    _vector_ d;

    d.x = b.x + s * c.x;
    d.y = b.y + s * c.y;
    d.z = b.z + s * c.z;

    return d;
}

_vector_ dsv_product(_vector_ b, double d) {

    _vector_ c;

    c.x = d * b.x;
    c.y = d * b.y;
    c.z = d * b.z;

    return c;
}
double vector(_vector_ p, int k) {
    if (k == 1) {
        return p.x;
    } else if (k == 2) {
        return p.y;
    } else if (k == 3) {
        return p.z;
    }
    printf("wrong spatial direction\n");
    exit(-1);
}
_gamma_ V1(_vector_ r, qdata dat, double x0, double y0, double z0, int mu) {

    _gamma_ V1;
    _complex_ I;
    I.re = 0;

    if (mu == 0) {

        V1 = gamma_sum(Dscalar_gamma_product(P().m, -1.0 * delta(x0, z0) * delta(x0 + a, y0) *
                                                        (1 - delta(x0, dat.L))),
                       Dscalar_gamma_product(P().p, 1.0 * delta(y0, z0) * delta(x0 - a, y0) *
                                                        (1 - delta(x0, 0.0))));
        return V1;

    } else if (mu == 1) {
        I.im = -sin(a * r.x);
        V1 = Dscalar_gamma_product(gamma_sum(Dscalar_gamma_product(gammamu(mu), cos(a * r.x)),
                                             Cscalar_gamma_product(Id(), I)),
                                   delta(x0, y0) * delta(x0, z0) *
                                       (1.0 - delta(x0, dat.L) - delta(x0, 0)));
        return V1;

    } else if (mu == 2) {
        I.im = -sin(a * r.y);
        V1 = Dscalar_gamma_product(gamma_sum(Dscalar_gamma_product(gammamu(mu), cos(a * r.y)),
                                             Cscalar_gamma_product(Id(), I)),
                                   delta(x0, y0) * delta(x0, z0) *
                                       (1.0 - delta(x0, dat.L) - delta(x0, 0)));
        return V1;

    } else if (mu == 3) {
        I.im = -sin(a * r.z);
        V1 = Dscalar_gamma_product(gamma_sum(Dscalar_gamma_product(gammamu(mu), cos(a * r.z)),
                                             Cscalar_gamma_product(Id(), I)),
                                   delta(x0, y0) * delta(x0, z0) *
                                       (1.0 - delta(x0, dat.L) - delta(x0, 0)));

        return V1;
    } else {

        exit(-1);
    }
}

_gamma_ V2(_vector_ r, qdata dat, double x0, double y0, double z0, int mu) {

    _gamma_ V2;
    _complex_ I;
    I.re = 0;

    if (mu == 0) {

        V2 = gamma_sum(Dscalar_gamma_product(P().m, -1.0 * delta(x0, z0) * delta(x0 + a, y0) *
                                                        (1.0 - delta(x0, dat.L))),
                       Dscalar_gamma_product(P().p, -1.0 * delta(y0, z0) * delta(x0 - a, y0) *
                                                        (1.0 - delta(x0, 0.0))));
        return V2;

    } else if (mu == 1) {
        I.im = sin(a * r.x);
        V2 = Dscalar_gamma_product(gamma_sum(Cscalar_gamma_product(gammamu(mu), I),
                                             Dscalar_gamma_product(Id(), -1.0 * cos(a * r.x))),
                                   delta(x0, y0) * delta(x0, z0) *
                                       (1.0 - delta(x0, dat.L) - delta(x0, 0)));
        return V2;

    } else if (mu == 2) {
        I.im = sin(a * r.y);
        V2 = Dscalar_gamma_product(gamma_sum(Cscalar_gamma_product(gammamu(mu), I),
                                             Dscalar_gamma_product(Id(), -1.0 * cos(a * r.y))),
                                   delta(x0, y0) * delta(x0, z0) *
                                       (1.0 - delta(x0, dat.L) - delta(x0, 0)));
        return V2;

    } else if (mu == 3) {
        I.im = sin(a * r.z);
        V2 = Dscalar_gamma_product(gamma_sum(Cscalar_gamma_product(gammamu(mu), I),
                                             Dscalar_gamma_product(Id(), -1.0 * cos(a * r.z))),
                                   delta(x0, y0) * delta(x0, z0) *
                                       (1.0 - delta(x0, dat.L) - delta(x0, 0)));
        return V2;

    } else {

        exit(-1);
    }
}

_gamma_ Sclover(_vector_ q, double x0, double z0, int mu) {

    _vector_ qtilde;
    _gamma_ zero_, Sclover;
    gamma_init(&zero_);

    qtilde.x = 1 / a * sin(a * q.x);
    qtilde.y = 1 / a * sin(a * q.y);
    qtilde.z = 1 / a * sin(a * q.z);

    if (mu == 0) {

        Sclover = Dscalar_gamma_product(gamma_sum3(Dscalar_gamma_product(sigma(1, 0), qtilde.x),
                                                   Dscalar_gamma_product(sigma(2, 0), qtilde.y),
                                                   Dscalar_gamma_product(sigma(3, 0), qtilde.z)),
                                        0.25 * (delta(x0, z0) + delta(x0 - a, z0)));

        return Sclover;

    } else if (mu == 1) {

        _complex_ f;
        f.re = 0;
        f.im = 0.5 * (delta(x0 + a, z0) - delta(x0 - a, z0));

        _gamma_ temp;
        temp = gamma_sum3(Dscalar_gamma_product(sigma(1, mu), qtilde.x * delta(x0, z0)),
                          Dscalar_gamma_product(sigma(2, mu), qtilde.y * delta(x0, z0)),
                          Dscalar_gamma_product(sigma(3, mu), qtilde.z * delta(x0, z0)));

        Sclover = Dscalar_gamma_product(gamma_sum(Cscalar_gamma_product(sigma(0, mu), f), temp),
                                        0.5 * cos(0.5 * q.x));

        return Sclover;

    } else if (mu == 2) {

        _complex_ f;
        f.re = 0;
        f.im = 0.5 * (delta(x0 + a, z0) - delta(x0 - a, z0));

        _gamma_ temp;
        temp = gamma_sum3(Dscalar_gamma_product(sigma(1, mu), qtilde.x * delta(x0, z0)),
                          Dscalar_gamma_product(sigma(2, mu), qtilde.y * delta(x0, z0)),
                          Dscalar_gamma_product(sigma(3, mu), qtilde.z * delta(x0, z0)));

        Sclover = Dscalar_gamma_product(gamma_sum(Cscalar_gamma_product(sigma(0, mu), f), temp),
                                        0.5 * cos(0.5 * q.y));

        return Sclover;

    } else if (mu == 3) {

        _complex_ f;
        f.re = 0;
        f.im = 0.5 * (delta(x0 + a, z0) - delta(x0 - a, z0));

        _gamma_ temp;
        temp = gamma_sum3(Dscalar_gamma_product(sigma(1, mu), qtilde.x * delta(x0, z0)),
                          Dscalar_gamma_product(sigma(2, mu), qtilde.y * delta(x0, z0)),
                          Dscalar_gamma_product(sigma(3, mu), qtilde.z * delta(x0, z0)));

        Sclover = Dscalar_gamma_product(gamma_sum(Cscalar_gamma_product(sigma(0, mu), f), temp),
                                        0.5 * cos(0.5 * q.z));

        return Sclover;

    } else {

        exit(-1);
    }
}

_gamma_ Va(_vector_ p1, _vector_ p, _vector_ q, qdata dat, double x0, double y0, double z0,
           int mu) {

    _vector_ r;

    r = dsv_product(vector_sd(p1, p, -1), 0.5);

    return gamma_sum(
        V1(r, dat, x0, y0, z0, mu),
        Dscalar_gamma_product(Sclover(q, x0, z0, mu),
                              dat.csw * delta(x0, y0) * (1.0 - delta(x0, dat.L) - delta(x0, 0))));
}

_gamma_ Vab(_vector_ p1, _vector_ p, _vector_ q, _vector_ q1, qdata dat, double x0, double y0,
            double z0, double z01, int mu, int nu) {
    (void)q;
    (void)q1;
    _vector_ r;

    r = dsv_product(vector_sd(p1, p, -1), 0.5);

    return Dscalar_gamma_product(V2(r, dat, x0, y0, z0, mu), 0.5 * delta(z0, z01) * delta(mu, nu));
}
_gamma_ sigma1_precomp(qdata dat, int f, _gamma_ (*prop)[dat.U][2], _vector_ q, int s0, int t0,
                       int u0, int s01, int t01, int u01) {

    int mu;
    _gamma_ s;
    gamma_init(&s);
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);

    for (mu = 0; mu < 4; mu++) {

        s = gamma_sum(s,
                      Dscalar_gamma_product(
                          gamma_product3(Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t01, u0, mu),
                                         prop[t01][s01][f],
                                         Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                            dsv_product(q, -1.0), dat, s01, t0, u01, mu)),
                          (1.0 / (dat.L * dat.L * dat.L)) * Dp(q, dat, u01, u0, mu, mu)));
    }

    return s;
}
_gamma_ sigma1(qdata dat, int f, int i, int j, int k, int s0, int t0, int u0, int s01, int t01,
               int u01) {

    _gamma_ s;
    _vector_ q;
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop);
    ChiSf_num(dat, i, j, k, 1, prop);
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;
    s = sigma1_precomp(dat, f, prop, q, s0, t0, u0, s01, t01, u01);

    free(prop);
    return s;
}
_gamma_ sigma2(qdata dat, int i, int j, int k, int s0, int t0, int u0, int u01) {

    int mu;

    _gamma_ s;
    gamma_init(&s);
    _vector_ q;
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    for (mu = 0; mu < 4; mu++) {

        s = gamma_sum(s,
                      Dscalar_gamma_product(Vab(theta_l, dsv_product(theta_l, -1.0), q,
                                                dsv_product(q, -1), dat, s0, t0, u0, u01, mu, mu),
                                            ((-1.0) / (2.0 * dat.L * dat.L * dat.L)) *
                                                Dp(q, dat, u01, u0, mu, mu)));
    }

    return s;
}

_gamma_ Gamma1_precomp(qdata dat, _gamma_ GX, int f1, int f2, _gamma_ (*prop)[dat.U][2], _vector_ q,
                       int x0, int s0, int t0, int u0, int s01, int t01, int u01) {

    int mu;
    _gamma_ s;
    gamma_init(&s);
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    for (mu = 0; mu < 4; mu++) {
        s = gamma_sum(s,
                      Dscalar_gamma_product(
                          gamma_product3(Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                            q, dat, s0, t01, u0, mu),
                                         Sf_GX_Sfp(dat, GX, t01, prop, x0, prop, s01, f1, f2),
                                         Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                            dsv_product(q, -1.0), dat, s01, t0, u01, mu)),
                          (1.0 / (dat.L * dat.L * dat.L)) * Dp(q, dat, u01, u0, mu, mu)));
    }
    return s;
}

_gamma_ Gamma1(qdata dat, _gamma_ GX, int f1, int f2, int i, int j, int k, int x0, int s0, int t0,
               int u0, int s01, int t01, int u01) {

    _gamma_ s;
    _vector_ q;
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop);
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;
    ChiSf_num(dat, i, j, k, 1, prop);
    s = Gamma1_precomp(dat, GX, f1, f2, prop, q, x0, s0, t0, u0, s01, t01, u01);
    free(prop);
    return s;
}

_gammaF_ Gamma1i_precomp(qdata dat, int f1, int f2, _gamma_ (*prop)[dat.U][2], _vector_ q, int x0,
                         int s0, int t0, int u0, int s01, int t01, int u01) {

    int mu;
    _gammaF_ s;
    gamma_init(&s.u);
    gamma_init(&s.d);
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);

    for (mu = 0; mu < 4; mu++) {

        s.u = gamma_sum(s.u,
                        Dscalar_gamma_product(
                            gamma_product3(Va(theta_l, dsv_product(vector_sd(theta_l, q, 1), -1.0),
                                              q, dat, s0, t01, u0, mu),
                                           Sf_Ps_Sfp(dat, t01, prop, x0, prop, s01, f1, f2).u,
                                           Va(vector_sd(theta_l, q, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s01, t0, u01, mu)),
                            1.0 / (dat.L * dat.L * dat.L) * Dp(q, dat, u01, u0, mu, mu)));

        s.d = gamma_sum(s.d,
                        Dscalar_gamma_product(
                            gamma_product3(Va(theta_l, dsv_product(vector_sd(theta_l, q, 1), -1.0),
                                              q, dat, s0, t01, u0, mu),
                                           Sf_Ps_Sfp(dat, t01, prop, x0, prop, s01, f1, f2).d,
                                           Va(vector_sd(theta_l, q, 1), dsv_product(theta_l, -1.0),
                                              dsv_product(q, -1.0), dat, s01, t0, u01, mu)),
                            1.0 / (dat.L * dat.L * dat.L) * Dp(q, dat, u01, u0, mu, mu)));
    }
    return s;
}

_gammaF_ Gamma1i(qdata dat, int f1, int f2, int i, int j, int k, int x0, int s0, int t0, int u0,
                 int s01, int t01, int u01) {

    _gammaF_ s;
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop);
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;
    ChiSf_num(dat, i, j, k, 1, prop);
    s = Gamma1i_precomp(dat, f1, f2, prop, q, x0, s0, t0, u0, s01, t01, u01);
    free(prop);
    return s;
}

_gammaF_ Gamma1ki_precomp(qdata dat, int f1, int f2, int dir, _gamma_ (*prop)[dat.U][2], _vector_ q,
                          int i, int j, int k, int x0, int s0, int t0, int u0, int s01, int t01,
                          int u01) {

    int mu;
    _gammaF_ s;
    gamma_init(&s.u);
    gamma_init(&s.d);
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);

    for (mu = 0; mu < 4; mu++) {

        s.u = gamma_sum(
            s.u,
            Dscalar_gamma_product(
                gamma_product3(Va(theta_l, dsv_product(vector_sd(theta_l, q, 1), -1.0), q, dat, s0,
                                  t01, u0, mu),
                               Sf_Pks_Sfp(dat, t01, prop, x0, prop, s01, f1, f2, i, j, k, dir).u,
                               Va(vector_sd(theta_l, q, 1), dsv_product(theta_l, -1.0),
                                  dsv_product(q, -1.0), dat, s01, t0, u01, mu)),
                1.0 / (dat.L * dat.L * dat.L) * Dp(q, dat, u01, u0, mu, mu)));

        s.d = gamma_sum(
            s.d,
            Dscalar_gamma_product(
                gamma_product3(Va(theta_l, dsv_product(vector_sd(theta_l, q, 1), -1.0), q, dat, s0,
                                  t01, u0, mu),
                               Sf_Pks_Sfp(dat, t01, prop, x0, prop, s01, f1, f2, i, j, k, dir).d,
                               Va(vector_sd(theta_l, q, 1), dsv_product(theta_l, -1.0),
                                  dsv_product(q, -1.0), dat, s01, t0, u01, mu)),
                1.0 / (dat.L * dat.L * dat.L) * Dp(q, dat, u01, u0, mu, mu)));
    }

    return s;
}

_gammaF_ Gamma1ki(qdata dat, int f1, int f2, int dir, int i, int j, int k, int x0, int s0, int t0,
                  int u0, int s01, int t01, int u01) {

    _gammaF_ s;
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop);
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    q.x = (2.0 * Pi * i) / dat.L;
    q.y = (2.0 * Pi * j) / dat.L;
    q.z = (2.0 * Pi * k) / dat.L;
    ChiSf_num(dat, i, j, k, 1, prop);
    s = Gamma1ki_precomp(dat, f1, f2, dir, prop, q, i, j, k, x0, s0, t0, u0, s01, t01, u01);
    free(prop);
    return s;
}

double Dp(_vector_ p, qdata dat, int x0, int y0, int mu, int nu) {

    double eps, mod;
    mod = p.x * p.x + p.y * p.y + p.z * p.z;
    _vector_ phat;
    phat.x = 2 / a * sin(a * p.x / 2);
    phat.y = 2 / a * sin(a * p.y / 2);
    phat.z = 2 / a * sin(a * p.z / 2);

    eps =
        (1.0 / a) * acosh(1 + 0.5 * a * a * (phat.x * phat.x + phat.y * phat.y + phat.z * phat.z));

    double f;
    f = delta(mu, nu) * a / (sinh(a * eps) * sinh(eps * dat.L));

    if (mod != 0.0) {

        if (mu != 0 && nu != 0) {

            if (x0 >= y0) {

                return f * sinh(eps * (dat.L - x0)) * sinh(eps * y0);

            } else {

                return f * sinh(eps * (dat.L - y0)) * sinh(eps * x0);
            }

        } else if (mu == 0 && nu == 0) {

            if (x0 >= y0) {

                return f * cosh(eps * (dat.L - x0 - 0.5 * a)) * cosh(eps * (y0 + 0.5 * a));

            } else {

                return f * cosh(eps * (dat.L - y0 - 0.5 * a)) * cosh(eps * (x0 + 0.5 * a));
            }

        } else {

            return 0.0;
        }

    } else {

        return D(dat, x0, y0, mu, nu);
    }

    exit(-1);
}

double D(qdata dat, int x0, int y0, int mu, int nu) {

    if (mu != 0 && nu != 0) {

        if (x0 >= y0) {

            return delta(mu, nu) * (dat.L - x0) * y0 / dat.L;

        } else {

            return delta(mu, nu) * (dat.L - y0) * x0 / dat.L;
        }

    } else if (mu == 0 && nu == 0) {

        if (x0 >= y0) {

            return y0 + a;

        } else {

            return x0 + a;
        }

    } else {

        return 0;
    }

    exit(-1);
}

void D_prop(qdata dat, double ******D_mp) {

    int i, j, k, x0, y0, mu;

    _vector_ q;

    for (i = 0; i < dat.L; i++) {
        for (j = 0; j < dat.L; j++) {
            for (k = 0; k < dat.L; k++) {

                q.x = (2.0 * Pi / dat.L) * (i);
                q.y = (2.0 * Pi / dat.L) * (j);
                q.z = (2.0 * Pi / dat.L) * (k);

                for (x0 = 0; x0 < dat.L; x0++) {
                    for (y0 = 0; y0 < dat.L; y0++) {
                        for (mu = 0; mu < 4; mu++) {
                            D_mp[i][j][k][x0][y0][mu] = Dp(q, dat, x0, y0, mu, mu);
                        }
                    }
                }
            }
        }
    }

    return;
}
void Glu_prop(qdata dat, double (*D)[dat.L][dat.L][dat.L][dat.L][4]) {
    int i, j, k, x0, y0, mu;

    _vector_ q;

    for (i = 0; i < dat.L; i++) {
        for (j = 0; j < dat.L; j++) {
            for (k = 0; k < dat.L; k++) {

                q.x = (2.0 * Pi / dat.L) * (i);
                q.y = (2.0 * Pi / dat.L) * (j);
                q.z = (2.0 * Pi / dat.L) * (k);

                for (x0 = 0; x0 < dat.L; x0++) {
                    for (y0 = 0; y0 < dat.L; y0++) {
                        for (mu = 0; mu < 4; mu++) {

                            D[i][j][k][x0][y0][mu] = Dp(q, dat, x0, y0, mu, mu);
                        }
                    }
                }
            }
        }
    }

    return;
}
double mu_min(qdata dat, int mu) {
    if (dat.diag_g == 1) {
        return mu;
    } else
        return 0;
}
double mu_max(qdata dat, int mu) {
    if (dat.diag_g == 1) {
        return mu;
    } else
        return 4;
}
