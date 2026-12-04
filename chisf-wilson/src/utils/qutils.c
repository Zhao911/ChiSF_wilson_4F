#define QUTILS_C

#include <stdlib.h>
#include <math.h>
#include <vutils.h>
#include <qutils.h>

_interval_ ext_q(int x0, qdata dat) {
    _interval_ x;

    if (x0 == 0) {

        x.xi = 0;
        x.xf = 1;
        return x;

    } else if (x0 == dat.L) {

        x.xi = dat.L - 1;
        x.xf = dat.L - 1;
        return x;

    } else {

        x.xi = x0 - 1;
        x.xf = x0 + 1;
        return x;
    }
}

_interval_ ext_g(int x0, qdata dat) {

    _interval_ x;

    if (x0 == 0) {

        x.xi = 0;
        x.xf = 1;
        return x;

    } else if (x0 == dat.L) {

        x.xi = dat.L - 1;
        x.xf = dat.L - 1;
        return x;

    } else if (x0 == dat.L - 1) {

        x.xi = dat.L - 2;
        x.xf = dat.L - 1;
        return x;

    } else {

        x.xi = x0 - 1;
        x.xf = x0 + 1;
        return x;
    }
}

double sign(int x0, int y0) {

    double t = x0 - y0;

    if (t < 0) {

        return -1.0;

    } else if (t > 0) {

        return 1.0;

    } else {

        return 0.0;
    }
}

double delta(int x0, int y0) {

    if (x0 == y0) {

        return 1.0;

    } else {

        return 0.0;
    }
}

double theta(int x0, int y0) {

    if (x0 > y0) {

        return 1.0;

    } else {

        return 0.0;
    }
}

double A(_vector_ p, double m0) {

    return 1.0 + a * m0 +
           (2.0 / (a * a)) *
               (sin(a * p.x / 2.0) * sin(a * p.x / 2.0) + sin(a * p.y / 2.0) * sin(a * p.y / 2.0) +
                sin(a * p.z / 2.0) * sin(a * p.z / 2.0));
}

_gamma_ ADs(_vector_ p, qdata dat) {

    _vector_ pp = {.x = p.x + dat.theta.x / dat.L,
                   .y = p.y + dat.theta.y / dat.L,
                   .z = p.z + dat.theta.z / dat.L};
    _vector_ ph = {.x = (2.0 / a) * sin(pp.x / 2),
                   .y = (2.0 / a) * sin(pp.y / 2),
                   .z = (2.0 / a) * sin(pp.z / 2)};
    _Cvector_ pt = {.x.re = 0,
                    .y.re = 0,
                    .z.re = 0,
                    .x.im = 1 / a * sin(pp.x * a),
                    .y.im = 1 / a * sin(pp.y * a),
                    .z.im = 1 / a * sin(pp.z * a)};
    double pmod = 0.5 * (ph.x * ph.x + ph.y * ph.y + ph.z * ph.z);

    return gamma_sum4(Cscalar_gamma_product(gammamu(1), pt.x),
                      Cscalar_gamma_product(gammamu(2), pt.y),
                      Cscalar_gamma_product(gammamu(3), pt.z), Dscalar_gamma_product(Id(), pmod));
}

double W(_vector_ p, double m0) {

    return (2.0 / a) * asinh(sqrt((a * a *
                                       (sin(a * p.x) * sin(a * p.x) + sin(a * p.y) * sin(a * p.y) +
                                        sin(a * p.z) * sin(a * p.z)) +
                                   (A(p, m0) - 1) * (A(p, m0) - 1)) /
                                  (4.0 * A(p, m0))));
}

double M(_vector_ p, double m0) {

    return (1.0 / a) * (A(p, m0) - cosh(a * W(p, m0)));
}

double W_tilde(_vector_ p, double m0) {

    return (1.0 / a) * sinh(a * W(p, m0));
}

_pm_ G(_vector_ p, qdata dat, double x0, double y0) {

    _pm_ G;

    double mod = p.x * p.x + p.y * p.y + p.z * p.z;

    if (dat.m == 0.0 && mod == 0.0) {

        G.p = -0.5 * (fabs(x0 - y0) - x0 - y0 - a * tau);

        G.m = -0.5 * (fabs(x0 - y0) + x0 + y0 - 2.0 * dat.L - a * tau);

    } else {

        G.p = 1.0 /
              (2.0 * W_tilde(p, dat.m) * A(p, dat.m) * cosh(W(p, dat.m) * (dat.L + a * tau))) *
              (-sinh(W(p, dat.m) * (fabs(x0 - y0) - (dat.L + a * tau))) +
               sinh(W(p, dat.m) * (x0 + y0 - dat.L)));

        G.m = 1.0 /
              (2.0 * W_tilde(p, dat.m) * A(p, dat.m) * cosh(W(p, dat.m) * (dat.L + a * tau))) *
              (-sinh(W(p, dat.m) * (fabs(x0 - y0) - (dat.L + a * tau))) -
               sinh(W(p, dat.m) * (x0 + y0 - dat.L)));
    }

    return G;
}

_pm_ H(_vector_ p, qdata dat, double x0, double y0) {

    _pm_ H;

    H.p = 1.0 / (2.0 * A(p, dat.m) * cosh(W(p, dat.m) * (dat.L + a * tau))) *
          (sign(x0, y0) * cosh(W(p, dat.m) * (fabs(x0 - y0) - (dat.L + a * tau))) -
           cosh(W(p, dat.m) * (x0 + y0 - dat.L)));

    H.m = 1.0 / (2.0 * A(p, dat.m) * cosh(W(p, dat.m) * (dat.L + a * tau))) *
          (sign(x0, y0) * cosh(W(p, dat.m) * (fabs(x0 - y0) - (dat.L + a * tau))) +
           cosh(W(p, dat.m) * (x0 + y0 - dat.L)));

    return H;
}

_gammaF_ S(_vector_ p, qdata dat, double x0, double y0) {

    _gamma_ p1;
    _gammaF_ s, p2;
    _gammaFpm_ Q;
    _Cvector_ ptilde;
    _vector_ pp = {.x = p.x + dat.theta.x / dat.L,
                   .y = p.y + dat.theta.y / dat.L,
                   .z = p.z + dat.theta.z / dat.L};

    Q = Qtilde();
    ptilde.x.re = 0.0;
    ptilde.y.re = 0.0;
    ptilde.z.re = 0.0;
    ptilde.x.im = -(1.0 / a) * sin(a * pp.x);
    ptilde.y.im = -(1.0 / a) * sin(a * pp.y);
    ptilde.z.im = -(1.0 / a) * sin(a * pp.z);

    p1 = gamma_sum4(
        Cscalar_gamma_product(gammamu(1), ptilde.x), Cscalar_gamma_product(gammamu(2), ptilde.y),
        Cscalar_gamma_product(gammamu(3), ptilde.z), Dscalar_gamma_product(Id(), M(pp, dat.m)));

    p2.u = gamma_sum(Dscalar_gamma_product(Q.p.u, G(p, dat, x0, y0).p),
                     Dscalar_gamma_product(Q.m.u, G(pp, dat, x0, y0).m));
    p2.d = gamma_sum(Dscalar_gamma_product(Q.p.d, G(p, dat, x0, y0).p),
                     Dscalar_gamma_product(Q.m.d, G(pp, dat, x0, y0).m));

    s.u = gamma_sum4(Dscalar_gamma_product(Id(), delta(x0, y0) / (2.0 * A(pp, dat.m))),
                     Dscalar_gamma_product(gamma_product(gammamu(0), Q.p.u), H(pp, dat, x0, y0).p),
                     Dscalar_gamma_product(gamma_product(gammamu(0), Q.m.u), H(pp, dat, x0, y0).m),
                     gamma_product(p1, p2.u));

    s.d = gamma_sum4(Dscalar_gamma_product(Id(), delta(x0, y0) / (2.0 * A(pp, dat.m))),
                     Dscalar_gamma_product(gamma_product(gammamu(0), Q.p.d), H(pp, dat, x0, y0).p),
                     Dscalar_gamma_product(gamma_product(gammamu(0), Q.m.d), H(pp, dat, x0, y0).m),
                     gamma_product(p1, p2.d));

    return s;
}

_gamma_ Sf_Q5p_Sfp(qdata dat, int t0, _gamma_ (*S1)[dat.U][2], int x0, _gamma_ (*S2)[dat.U][2],
                   int s0, int f1, int f2) {

    return gamma_product3(S1[t0][x0][f1], Q5p(f1, f2), S2[x0][s0][f2]);
}

_gamma_ Sf_Qkp_Sfp(qdata dat, int t0, _gamma_ (*S1)[dat.U][2], int x0, _gamma_ (*S2)[dat.U][2],
                   int s0, int f1, int f2, int dir) {

    return gamma_product3(S1[t0][x0][f1], Qkp(f1, f2, dir), S2[x0][s0][f2]);
}

_gamma_ Sf_GX_Sfp(qdata dat, _gamma_ GX, int t0, _gamma_ (*S1)[dat.U][2], int x0,
                  _gamma_ (*S2)[dat.U][2], int s0, int f1, int f2) {

    return gamma_product3(S1[t0][x0][f1], GX, S2[x0][s0][f2]);
}

_gammaF_ Sf_Ps_Sfp(qdata dat, int t0, _gamma_ (*S1)[dat.U][2], int x0, _gamma_ (*S2)[dat.U][2],
                   int s0, int f1, int f2) {
    _gammaF_ s;
    gamma_init(&s.u);
    gamma_init(&s.d);
    s.u = gamma_product3(S1[t0][x0 + 1][f1], P().p, S2[x0][s0][f2]);
    s.d = gamma_product3(S1[t0][x0][f1], P().m, S2[x0 + 1][s0][f2]);
    return s;
}

_gammaF_ Sf_Pks_Sfp(qdata dat, int t0, _gamma_ (*S1)[dat.U][2], int x0, _gamma_ (*S2)[dat.U][2],
                    int s0, int f1, int f2, int i, int j, int k, int dir) {
    _complex_ zp, zm;
    double pi[3] = {pi[0] = i, pi[1] = j, pi[2] = k};
    zm.re = cos(a * pi[dir - 1] * Pi * 2.0 / dat.L);
    zm.im = -1.0 * sin(a * pi[dir - 1] * Pi * 2.0 / dat.L);
    zp.re = cos(a * pi[dir - 1] * Pi * 2.0 / dat.L);
    zp.im = 1.0 * sin(a * pi[dir - 1] * Pi * 2.0 / dat.L);

    _gammaF_ s;
    gamma_init(&s.u);
    gamma_init(&s.d);
    s.u = gamma_product3(S1[t0][x0][f1], Cscalar_gamma_product(Pk(dir).p, zm), S2[x0][s0][f2]);
    s.d = gamma_product3(S1[t0][x0][f1], Cscalar_gamma_product(Pk(dir).m, zp), S2[x0][s0][f2]);
    return s;
}
