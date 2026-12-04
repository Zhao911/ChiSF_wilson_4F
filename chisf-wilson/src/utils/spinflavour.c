#define SPINFLAVOUR_C

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <spinflavour.h>

_gamma_ gamma_0 = {.c1.c1.re = 0,
                   .c1.c2.re = 0,
                   .c1.c3.re = 1,
                   .c1.c4.re = 0,
                   .c2.c1.re = 0,
                   .c2.c2.re = 0,
                   .c2.c3.re = 0,
                   .c2.c4.re = 1,
                   .c3.c1.re = 1,
                   .c3.c2.re = 0,
                   .c3.c3.re = 0,
                   .c3.c4.re = 0,
                   .c4.c1.re = 0,
                   .c4.c2.re = 1,
                   .c4.c3.re = 0,
                   .c4.c4.re = 0,
                   .c1.c1.im = 0,
                   .c1.c2.im = 0,
                   .c1.c3.im = 0,
                   .c1.c4.im = 0,
                   .c2.c1.im = 0,
                   .c2.c2.im = 0,
                   .c2.c3.im = 0,
                   .c2.c4.im = 0,
                   .c3.c1.im = 0,
                   .c3.c2.im = 0,
                   .c3.c3.im = 0,
                   .c3.c4.im = 0,
                   .c4.c1.im = 0,
                   .c4.c2.im = 0,
                   .c4.c3.im = 0,
                   .c4.c4.im = 0},
        gamma_1 = {.c1.c1.re = 0,
                   .c1.c2.re = 0,
                   .c1.c3.re = 0,
                   .c1.c4.re = 0,
                   .c2.c1.re = 0,
                   .c2.c2.re = 0,
                   .c2.c3.re = 0,
                   .c2.c4.re = 0,
                   .c3.c1.re = 0,
                   .c3.c2.re = 0,
                   .c3.c3.re = 0,
                   .c3.c4.re = 0,
                   .c4.c1.re = 0,
                   .c4.c2.re = 0,
                   .c4.c3.re = 0,
                   .c4.c4.re = 0,
                   .c1.c1.im = 0,
                   .c1.c2.im = 0,
                   .c1.c3.im = 0,
                   .c1.c4.im = -1,
                   .c2.c1.im = 0,
                   .c2.c2.im = 0,
                   .c2.c3.im = -1,
                   .c2.c4.im = 0,
                   .c3.c1.im = 0,
                   .c3.c2.im = 1,
                   .c3.c3.im = 0,
                   .c3.c4.im = 0,
                   .c4.c1.im = 1,
                   .c4.c2.im = 0,
                   .c4.c3.im = 0,
                   .c4.c4.im = 0},
        gamma_2 = {.c1.c1.re = 0,
                   .c1.c2.re = 0,
                   .c1.c3.re = 0,
                   .c1.c4.re = -1,
                   .c2.c1.re = 0,
                   .c2.c2.re = 0,
                   .c2.c3.re = 1,
                   .c2.c4.re = 0,
                   .c3.c1.re = 0,
                   .c3.c2.re = 1,
                   .c3.c3.re = 0,
                   .c3.c4.re = 0,
                   .c4.c1.re = -1,
                   .c4.c2.re = 0,
                   .c4.c3.re = 0,
                   .c4.c4.re = 0,
                   .c1.c1.im = 0,
                   .c1.c2.im = 0,
                   .c1.c3.im = 0,
                   .c1.c4.im = 0,
                   .c2.c1.im = 0,
                   .c2.c2.im = 0,
                   .c2.c3.im = 0,
                   .c2.c4.im = 0,
                   .c3.c1.im = 0,
                   .c3.c2.im = 0,
                   .c3.c3.im = 0,
                   .c3.c4.im = 0,
                   .c4.c1.im = 0,
                   .c4.c2.im = 0,
                   .c4.c3.im = 0,
                   .c4.c4.im = 0},
        gamma_3 = {.c1.c1.re = 0,
                   .c1.c2.re = 0,
                   .c1.c3.re = 0,
                   .c1.c4.re = 0,
                   .c2.c1.re = 0,
                   .c2.c2.re = 0,
                   .c2.c3.re = 0,
                   .c2.c4.re = 0,
                   .c3.c1.re = 0,
                   .c3.c2.re = 0,
                   .c3.c3.re = 0,
                   .c3.c4.re = 0,
                   .c4.c1.re = 0,
                   .c4.c2.re = 0,
                   .c4.c3.re = 0,
                   .c4.c4.re = 0,
                   .c1.c1.im = 0,
                   .c1.c2.im = 0,
                   .c1.c3.im = -1,
                   .c1.c4.im = 0,
                   .c2.c1.im = 0,
                   .c2.c2.im = 0,
                   .c2.c3.im = 0,
                   .c2.c4.im = 1,
                   .c3.c1.im = 1,
                   .c3.c2.im = 0,
                   .c3.c3.im = 0,
                   .c3.c4.im = 0,
                   .c4.c1.im = 0,
                   .c4.c2.im = -1,
                   .c4.c3.im = 0,
                   .c4.c4.im = 0},

        gamma_5 = {.c1.c1.re = -1,
                   .c1.c2.re = 0,
                   .c1.c3.re = 0,
                   .c1.c4.re = 0,
                   .c2.c1.re = 0,
                   .c2.c2.re = -1,
                   .c2.c3.re = 0,
                   .c2.c4.re = 0,
                   .c3.c1.re = 0,
                   .c3.c2.re = 0,
                   .c3.c3.re = 1,
                   .c3.c4.re = 0,
                   .c4.c1.re = 0,
                   .c4.c2.re = 0,
                   .c4.c3.re = 0,
                   .c4.c4.re = 1,
                   .c1.c1.im = 0,
                   .c1.c2.im = 0,
                   .c1.c3.im = 0,
                   .c1.c4.im = 0,
                   .c2.c1.im = 0,
                   .c2.c2.im = 0,
                   .c2.c3.im = 0,
                   .c2.c4.im = 0,
                   .c3.c1.im = 0,
                   .c3.c2.im = 0,
                   .c3.c3.im = 0,
                   .c3.c4.im = 0,
                   .c4.c1.im = 0,
                   .c4.c2.im = 0,
                   .c4.c3.im = 0,
                   .c4.c4.im = 0},
        Identity = {.c1.c1.re = 1,
                    .c1.c2.re = 0,
                    .c1.c3.re = 0,
                    .c1.c4.re = 0,
                    .c2.c1.re = 0,
                    .c2.c2.re = 1,
                    .c2.c3.re = 0,
                    .c2.c4.re = 0,
                    .c3.c1.re = 0,
                    .c3.c2.re = 0,
                    .c3.c3.re = 1,
                    .c3.c4.re = 0,
                    .c4.c1.re = 0,
                    .c4.c2.re = 0,
                    .c4.c3.re = 0,
                    .c4.c4.re = 1,
                    .c1.c1.im = 0,
                    .c1.c2.im = 0,
                    .c1.c3.im = 0,
                    .c1.c4.im = 0,
                    .c2.c1.im = 0,
                    .c2.c2.im = 0,
                    .c2.c3.im = 0,
                    .c2.c4.im = 0,
                    .c3.c1.im = 0,
                    .c3.c2.im = 0,
                    .c3.c3.im = 0,
                    .c3.c4.im = 0,
                    .c4.c1.im = 0,
                    .c4.c2.im = 0,
                    .c4.c3.im = 0,
                    .c4.c4.im = 0};

void gamma_init(_gamma_ *g) {

    (*g).c1.c1.re = 0;
    (*g).c1.c2.re = 0;
    (*g).c1.c3.re = 0;
    (*g).c1.c4.re = 0;
    (*g).c2.c1.re = 0;
    (*g).c2.c2.re = 0;
    (*g).c2.c3.re = 0;
    (*g).c2.c4.re = 0;
    (*g).c3.c1.re = 0;
    (*g).c3.c2.re = 0;
    (*g).c3.c3.re = 0;
    (*g).c3.c4.re = 0;
    (*g).c4.c1.re = 0;
    (*g).c4.c2.re = 0;
    (*g).c4.c3.re = 0;
    (*g).c4.c4.re = 0;

    (*g).c1.c1.im = 0;
    (*g).c1.c2.im = 0;
    (*g).c1.c3.im = 0;
    (*g).c1.c4.im = 0;
    (*g).c2.c1.im = 0;
    (*g).c2.c2.im = 0;
    (*g).c2.c3.im = 0;
    (*g).c2.c4.im = 0;
    (*g).c3.c1.im = 0;
    (*g).c3.c2.im = 0;
    (*g).c3.c3.im = 0;
    (*g).c3.c4.im = 0;
    (*g).c4.c1.im = 0;
    (*g).c4.c2.im = 0;
    (*g).c4.c3.im = 0;
    (*g).c4.c4.im = 0;

    return;
}

_gamma_ gammamu(int mu) {

    if (mu == 0) {
        return gamma_0;
    }

    if (mu == 1) {

        return gamma_1;
    }
    if (mu == 2) {

        return gamma_2;
    }
    if (mu == 3) {

        return gamma_3;
    }

    exit(-1);
}

_gamma_ gamma5(void) {

    return gamma_5;
}
_gamma_ gamma05(void) {

    return gamma_product(gamma_0, gamma_5);
}

_gamma_ Id(void) {

    return Identity;
}
_gamma_ bil_type(int bil_name) {
    _gamma_ flag;
    if (bil_name == 1) {
        flag = gamma_0;
    } else if (bil_name == 2) {
        flag = gamma_product(gamma_0, gamma_5);
    } else if (bil_name == 3) {
        flag = Identity;
    } else if (bil_name == 4) {
        flag = gamma_5;
    } else {
        printf("No Dirac structure found for bil_name=%d, please choose a value 1,...,4\n",
               bil_name);
        exit(-1);
    }
    return flag;
}
_gammaF_ fer4_struct(int k) {
    _gammaF_ fer4;
    if (k == 1) {
        fer4.u = Identity;
        fer4.d = gamma_5;
    } else if (k == 2) {
        fer4.u = gamma_5;
        fer4.d = Identity;
    } else if (k == 3) {
        fer4.u = gamma_0;
        fer4.d = gamma_product(gamma_0, gamma_5);
    } else if (k == 4) {
        fer4.u = gamma_1;
        fer4.d = gamma_product(gamma_1, gamma_5);
    } else if (k == 5) {
        fer4.u = gamma_2;
        fer4.d = gamma_product(gamma_2, gamma_5);
    } else if (k == 6) {
        fer4.u = gamma_3;
        fer4.d = gamma_product(gamma_3, gamma_5);
    } else if (k == 7) {
        fer4.u = gamma_product(gamma_0, gamma_5);
        fer4.d = gamma_0;
    } else if (k == 8) {
        fer4.u = gamma_product(gamma_1, gamma_5);
        fer4.d = gamma_1;
    } else if (k == 9) {
        fer4.u = gamma_product(gamma_2, gamma_5);
        fer4.d = gamma_2;
    } else if (k == 10) {
        fer4.u = gamma_product(gamma_3, gamma_5);
        fer4.d = gamma_3;
    } else if (k == 11) {
        fer4.u = T(0, 1);
        fer4.d = Ttilde(0, 1);
    } else if (k == 12) {
        fer4.u = T(0, 2);
        fer4.d = Ttilde(0, 2);
    } else if (k == 13) {
        fer4.u = T(0, 3);
        fer4.d = Ttilde(0, 3);
    } else if (k == 14) {
        fer4.u = T(1, 2);
        fer4.d = Ttilde(1, 2);
    } else if (k == 15) {
        fer4.u = T(1, 3);
        fer4.d = Ttilde(1, 3);
    } else if (k == 16) {
        fer4.u = T(2, 3);
        fer4.d = Ttilde(2, 3);
    } else {
        printf("No Dirac basis found for corr_type=%d, please choose a value 1,...,16\n", k);
        exit(-1);
    }
    return fer4;
}
char *bil_name(int i) {
    char *flag = NULL;
    if (i == 1) {
        flag = "V_0";
    } else if (i == 2) {
        flag = "A_0";
    } else if (i == 3) {
        flag = "S";
    } else if (i == 4) {
        flag = "P";
    } else {
        exit(-1);
    }
    return flag;
}
char *flav_type(int f1, int f2) {
    char *flag = NULL;
    if (f1 == 0 && f2 == 0) {
        flag = "uu";
    } else if (f1 == 0 && f2 == 1) {
        flag = "ud";
    } else if (f1 == 1 && f2 == 0) {
        flag = "du";
    } else if (f1 == 1 && f2 == 1) {
        flag = "dd";
    } else {
        printf("choosen flavurs doesn't match\n");
        exit(-1);
    }
    return flag;
}
char *corr(int i) {
    char *flag = NULL;
    if (i == 1) {
        flag = "_S_P";
    } else if (i == 2) {
        flag = "_P_S";
    } else if (i == 3) {
        flag = "_V0_A0";
    } else if (i == 4) {
        flag = "_V1_A1";
    } else if (i == 5) {
        flag = "_V2_A2";
    } else if (i == 6) {
        flag = "_V3_A3";
    } else if (i == 7) {
        flag = "_A0_V0";
    } else if (i == 8) {
        flag = "_A1_V1";
    } else if (i == 9) {
        flag = "_A2_V2";
    } else if (i == 10) {
        flag = "_A3_V3";
    } else if (i == 11) {
        flag = "_T01_Tt01";
    } else if (i == 12) {
        flag = "_T02_Tt02";
    } else if (i == 13) {
        flag = "_T03_Tt03";
    } else if (i == 14) {
        flag = "_T12_Tt12";
    } else if (i == 15) {
        flag = "_T13_Tt13";
    } else if (i == 16) {
        flag = "_T23_Tt23";
    } else {
        exit(-1);
    }
    return flag;
}

_gamma_ sigma(int mu, int nu) {

    _gamma_ sigma;
    _complex_ I;
    I.re = 0;
    I.im = 0.5;

    sigma = Cscalar_gamma_product(
        gamma_sum(gamma_product(gammamu(mu), gammamu(nu)),
                  Dscalar_gamma_product(gamma_product(gammamu(nu), gammamu(mu)), -1.0)),
        I);

    return sigma;
}

_gamma_ T(int mu, int nu) {
    _gamma_ T;
    _complex_ J;
    J.re = 0;
    J.im = 1;
    T = Cscalar_gamma_product(sigma(mu, nu), J);
    return T;
}

_gamma_ Ttilde(int mu, int nu) {
    _gamma_ Ttilde;
    _complex_ J;
    J.re = 0;
    J.im = 1;
    Ttilde = Cscalar_gamma_product(gamma_product(gamma_5, sigma(mu, nu)), J);
    return Ttilde;
}

_gammaFpm_ Qtilde(void) {

    _gammaFpm_ Q;
    _flavourC_ I;
    I.u.re = 0;
    I.u.im = 0.5;
    I.d.re = 0;
    I.d.im = -0.5;

    Q.p.u = gamma_sum(Dscalar_gamma_product(Id(), 0.5),
                      gamma_product(Cscalar_gamma_product(gammamu(0), I.u), gamma5()));
    Q.p.d = gamma_sum(Dscalar_gamma_product(Id(), 0.5),
                      gamma_product(Cscalar_gamma_product(gammamu(0), I.d), gamma5()));

    Q.m.u = gamma_sum(Dscalar_gamma_product(Id(), 0.5),
                      gamma_product(Cscalar_gamma_product(gammamu(0), I.d), gamma5()));
    Q.m.d = gamma_sum(Dscalar_gamma_product(Id(), 0.5),
                      gamma_product(Cscalar_gamma_product(gammamu(0), I.u), gamma5()));

    return Q;
}

_gammapm_ P(void) {

    _gammapm_ P;

    P.p = Dscalar_gamma_product(gamma_sum(Id(), gammamu(0)), 0.5);
    P.m = gamma_sum(Dscalar_gamma_product(Id(), 0.5), Dscalar_gamma_product(gammamu(0), -0.5));

    return P;
}

_gammapm_ Pk(int k) {

    _gammapm_ P;

    P.p = Dscalar_gamma_product(gamma_sum(Id(), gammamu(k)), 0.5);
    P.m = gamma_sum(Dscalar_gamma_product(Id(), 0.5), Dscalar_gamma_product(gammamu(k), -0.5));

    return P;
}

_gamma_ Q5(int f1, int f2) {
    if (f1 == 0 && f2 == 0) {
        return gamma_product3(gamma_0, gamma_5, Qtilde().m.u);
    } else if (f1 == 0 && f2 == 1) {
        return gamma_product(gamma_5, Qtilde().p.u);
    } else if (f1 == 1 && f2 == 0) {
        return gamma_product(gamma_5, Qtilde().m.u);
    } else if (f1 == 1 && f2 == 1) {
        return gamma_product3(gamma_0, gamma_5, Qtilde().p.u);
    } else
        printf("something wrong with flavours in Q5\n");
    exit(-1);
}
_gamma_ Qk(int f1, int f2, int dir) {
    if (f1 == 0 && f2 == 0) {
        return gamma_product(gammamu(dir), Qtilde().m.u);
    } else if (f1 == 0 && f2 == 1) {
        return gamma_product3(gamma_0, gammamu(dir), Qtilde().p.u);
    } else if (f1 == 1 && f2 == 0) {
        return gamma_product3(gamma_0, gammamu(dir), Qtilde().m.u);
    } else if (f1 == 1 && f2 == 1) {
        return gamma_product(gammamu(dir), Qtilde().p.u);
    } else
        printf("something wrong with flavours in Qk\n");
    exit(-1);
}
_gamma_ Q5p(int f1, int f2) {
    if (f1 == 0 && f2 == 0) {
        return Dscalar_gamma_product(gamma_product3(gamma_0, gamma_5, Qtilde().p.u), -1.0);
    } else if (f1 == 0 && f2 == 1) {
        return gamma_product(gamma_5, Qtilde().m.u);
    } else if (f1 == 1 && f2 == 0) {
        return gamma_product(gamma_5, Qtilde().p.u);
    } else if (f1 == 1 && f2 == 1) {
        return Dscalar_gamma_product(gamma_product3(gamma_0, gamma_5, Qtilde().m.u), -1.0);
    } else
        printf("something wrong with flavours in Q5p\n");
    exit(-1);
}
_gamma_ Qkp(int f1, int f2, int dir) {
    if (f1 == 0 && f2 == 0) {
        return gamma_product(gammamu(dir), Qtilde().p.u);
    } else if (f1 == 0 && f2 == 1) {
        return Dscalar_gamma_product(gamma_product3(gamma_0, gammamu(dir), Qtilde().m.u), -1.0);
    } else if (f1 == 1 && f2 == 0) {
        return Dscalar_gamma_product(gamma_product3(gamma_0, gammamu(dir), Qtilde().p.u), -1.0);
    } else if (f1 == 1 && f2 == 1) {
        return gamma_product(gammamu(dir), Qtilde().m.u);
    } else
        printf("something wrong with flavours in Qkp\n");
    exit(-1);
}

_gamma_ Dscalar_gamma_product(_gamma_ g, double p) {

    _gamma_ gp;

    gp.c1.c1.re = g.c1.c1.re * p;
    gp.c1.c2.re = g.c1.c2.re * p;
    gp.c1.c3.re = g.c1.c3.re * p;
    gp.c1.c4.re = g.c1.c4.re * p;
    gp.c2.c1.re = g.c2.c1.re * p;
    gp.c2.c2.re = g.c2.c2.re * p;
    gp.c2.c3.re = g.c2.c3.re * p;
    gp.c2.c4.re = g.c2.c4.re * p;
    gp.c3.c1.re = g.c3.c1.re * p;
    gp.c3.c2.re = g.c3.c2.re * p;
    gp.c3.c3.re = g.c3.c3.re * p;
    gp.c3.c4.re = g.c3.c4.re * p;
    gp.c4.c1.re = g.c4.c1.re * p;
    gp.c4.c2.re = g.c4.c2.re * p;
    gp.c4.c3.re = g.c4.c3.re * p;
    gp.c4.c4.re = g.c4.c4.re * p;

    gp.c1.c1.im = g.c1.c1.im * p;
    gp.c1.c2.im = g.c1.c2.im * p;
    gp.c1.c3.im = g.c1.c3.im * p;
    gp.c1.c4.im = g.c1.c4.im * p;
    gp.c2.c1.im = g.c2.c1.im * p;
    gp.c2.c2.im = g.c2.c2.im * p;
    gp.c2.c3.im = g.c2.c3.im * p;
    gp.c2.c4.im = g.c2.c4.im * p;
    gp.c3.c1.im = g.c3.c1.im * p;
    gp.c3.c2.im = g.c3.c2.im * p;
    gp.c3.c3.im = g.c3.c3.im * p;
    gp.c3.c4.im = g.c3.c4.im * p;
    gp.c4.c1.im = g.c4.c1.im * p;
    gp.c4.c2.im = g.c4.c2.im * p;
    gp.c4.c3.im = g.c4.c3.im * p;
    gp.c4.c4.im = g.c4.c4.im * p;

    return gp;
}

_gamma_ Cscalar_gamma_product(_gamma_ g, _complex_ z) {

    _gamma_ gp;

    gp.c1.c1 = Cproduct(g.c1.c1, z);
    gp.c1.c2 = Cproduct(g.c1.c2, z);
    gp.c1.c3 = Cproduct(g.c1.c3, z);
    gp.c1.c4 = Cproduct(g.c1.c4, z);
    gp.c2.c1 = Cproduct(g.c2.c1, z);
    gp.c2.c2 = Cproduct(g.c2.c2, z);
    gp.c2.c3 = Cproduct(g.c2.c3, z);
    gp.c2.c4 = Cproduct(g.c2.c4, z);
    gp.c3.c1 = Cproduct(g.c3.c1, z);
    gp.c3.c2 = Cproduct(g.c3.c2, z);
    gp.c3.c3 = Cproduct(g.c3.c3, z);
    gp.c3.c4 = Cproduct(g.c3.c4, z);
    gp.c4.c1 = Cproduct(g.c4.c1, z);
    gp.c4.c2 = Cproduct(g.c4.c2, z);
    gp.c4.c3 = Cproduct(g.c4.c3, z);
    gp.c4.c4 = Cproduct(g.c4.c4, z);

    return gp;
}

_complex_ Cproduct(_complex_ z1, _complex_ z2) {

    _complex_ z3;

    z3.re = z1.re * z2.re - z1.im * z2.im;
    z3.im = z1.re * z2.im + z2.re * z1.im;

    return z3;
}

_complex_ Csum4(_complex_ z1, _complex_ z2, _complex_ z3, _complex_ z4) {

    _complex_ z;

    z.re = z1.re + z2.re + z3.re + z4.re;
    z.im = z1.im + z2.im + z3.im + z4.im;

    return z;
}
_complex_ Csum8(_complex_ z1, _complex_ z2, _complex_ z3, _complex_ z4, _complex_ z5, _complex_ z6,
                _complex_ z7, _complex_ z8) {

    _complex_ z;

    z.re = z1.re + z2.re + z3.re + z4.re + z5.re + z6.re + z7.re + z8.re;
    z.im = z1.im + z2.im + z3.im + z4.im + z5.im + z6.im + z7.im + z8.im;

    return z;
}

_complex_ Csum3(_complex_ z1, _complex_ z2, _complex_ z3) {

    _complex_ z;

    z.re = z1.re + z2.re + z3.re;
    z.im = z1.im + z2.im + z3.im;

    return z;
}

_complex_ Csum2(_complex_ z1, _complex_ z2) {

    _complex_ z;

    z.re = z1.re + z2.re;
    z.im = z1.im + z2.im;

    return z;
}

_complex_ Cdiff2(_complex_ z1, _complex_ z2) {

    _complex_ z;

    z.re = z1.re - z2.re;
    z.im = z1.im - z2.im;

    return z;
}

_complex_ Cscalar_product(_complex_ z, double d) {

    _complex_ w;

    w.re = d * z.re;
    w.im = d * z.im;

    return w;
}

_gamma_ gamma_product(_gamma_ a, _gamma_ b) {

    _gamma_ c;

    c.c1.c1 = Csum4(Cproduct(a.c1.c1, b.c1.c1), Cproduct(a.c1.c2, b.c2.c1),
                    Cproduct(a.c1.c3, b.c3.c1), Cproduct(a.c1.c4, b.c4.c1));
    c.c1.c2 = Csum4(Cproduct(a.c1.c1, b.c1.c2), Cproduct(a.c1.c2, b.c2.c2),
                    Cproduct(a.c1.c3, b.c3.c2), Cproduct(a.c1.c4, b.c4.c2));
    c.c1.c3 = Csum4(Cproduct(a.c1.c1, b.c1.c3), Cproduct(a.c1.c2, b.c2.c3),
                    Cproduct(a.c1.c3, b.c3.c3), Cproduct(a.c1.c4, b.c4.c3));
    c.c1.c4 = Csum4(Cproduct(a.c1.c1, b.c1.c4), Cproduct(a.c1.c2, b.c2.c4),
                    Cproduct(a.c1.c3, b.c3.c4), Cproduct(a.c1.c4, b.c4.c4));

    c.c2.c1 = Csum4(Cproduct(a.c2.c1, b.c1.c1), Cproduct(a.c2.c2, b.c2.c1),
                    Cproduct(a.c2.c3, b.c3.c1), Cproduct(a.c2.c4, b.c4.c1));
    c.c2.c2 = Csum4(Cproduct(a.c2.c1, b.c1.c2), Cproduct(a.c2.c2, b.c2.c2),
                    Cproduct(a.c2.c3, b.c3.c2), Cproduct(a.c2.c4, b.c4.c2));
    c.c2.c3 = Csum4(Cproduct(a.c2.c1, b.c1.c3), Cproduct(a.c2.c2, b.c2.c3),
                    Cproduct(a.c2.c3, b.c3.c3), Cproduct(a.c2.c4, b.c4.c3));
    c.c2.c4 = Csum4(Cproduct(a.c2.c1, b.c1.c4), Cproduct(a.c2.c2, b.c2.c4),
                    Cproduct(a.c2.c3, b.c3.c4), Cproduct(a.c2.c4, b.c4.c4));

    c.c3.c1 = Csum4(Cproduct(a.c3.c1, b.c1.c1), Cproduct(a.c3.c2, b.c2.c1),
                    Cproduct(a.c3.c3, b.c3.c1), Cproduct(a.c3.c4, b.c4.c1));
    c.c3.c2 = Csum4(Cproduct(a.c3.c1, b.c1.c2), Cproduct(a.c3.c2, b.c2.c2),
                    Cproduct(a.c3.c3, b.c3.c2), Cproduct(a.c3.c4, b.c4.c2));
    c.c3.c3 = Csum4(Cproduct(a.c3.c1, b.c1.c3), Cproduct(a.c3.c2, b.c2.c3),
                    Cproduct(a.c3.c3, b.c3.c3), Cproduct(a.c3.c4, b.c4.c3));
    c.c3.c4 = Csum4(Cproduct(a.c3.c1, b.c1.c4), Cproduct(a.c3.c2, b.c2.c4),
                    Cproduct(a.c3.c3, b.c3.c4), Cproduct(a.c3.c4, b.c4.c4));

    c.c4.c1 = Csum4(Cproduct(a.c4.c1, b.c1.c1), Cproduct(a.c4.c2, b.c2.c1),
                    Cproduct(a.c4.c3, b.c3.c1), Cproduct(a.c4.c4, b.c4.c1));
    c.c4.c2 = Csum4(Cproduct(a.c4.c1, b.c1.c2), Cproduct(a.c4.c2, b.c2.c2),
                    Cproduct(a.c4.c3, b.c3.c2), Cproduct(a.c4.c4, b.c4.c2));
    c.c4.c3 = Csum4(Cproduct(a.c4.c1, b.c1.c3), Cproduct(a.c4.c2, b.c2.c3),
                    Cproduct(a.c4.c3, b.c3.c3), Cproduct(a.c4.c4, b.c4.c3));
    c.c4.c4 = Csum4(Cproduct(a.c4.c1, b.c1.c4), Cproduct(a.c4.c2, b.c2.c4),
                    Cproduct(a.c4.c3, b.c3.c4), Cproduct(a.c4.c4, b.c4.c4));

    return c;
}

_gamma_ gamma_product3(_gamma_ a, _gamma_ b, _gamma_ c) {

    _gamma_ d;

    d = gamma_product(a, b);

    return gamma_product(d, c);
}

_gamma_ gamma_product4(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d) {

    _gamma_ temp1;

    temp1 = gamma_product3(a, b, c);

    return gamma_product(temp1, d);
}

_gamma_ gamma_product5(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e) {

    _gamma_ temp1;

    temp1 = gamma_product4(a, b, c, d);

    return gamma_product(temp1, e);
}

_gamma_ gamma_product6(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f) {

    _gamma_ temp1;

    temp1 = gamma_product5(a, b, c, d, e);

    return gamma_product(temp1, f);
}

_gamma_ gamma_product7(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f,
                       _gamma_ g) {

    _gamma_ temp1;

    temp1 = gamma_product6(a, b, c, d, e, f);

    return gamma_product(temp1, g);
}

_gamma_ gamma_product8(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                       _gamma_ h) {

    _gamma_ temp1;

    temp1 = gamma_product7(a, b, c, d, e, f, g);

    return gamma_product(temp1, h);
}

_gamma_ gamma_product9(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                       _gamma_ h, _gamma_ i) {

    _gamma_ temp1;

    temp1 = gamma_product8(a, b, c, d, e, f, g, h);

    return gamma_product(temp1, i);
}

_gamma_ gamma_product10(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                        _gamma_ h, _gamma_ i, _gamma_ l) {

    _gamma_ temp1;

    temp1 = gamma_product9(a, b, c, d, e, f, g, h, i);

    return gamma_product(temp1, l);
}
_gamma_ gamma_product11(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                        _gamma_ h, _gamma_ i, _gamma_ l, _gamma_ m) {

    _gamma_ temp1;

    temp1 = gamma_product10(a, b, c, d, e, f, g, h, i, l);

    return gamma_product(temp1, m);
}
_gamma_ gamma_product12(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                        _gamma_ h, _gamma_ i, _gamma_ l, _gamma_ m, _gamma_ n) {

    _gamma_ temp1;

    temp1 = gamma_product11(a, b, c, d, e, f, g, h, i, l, m);

    return gamma_product(temp1, n);
}
_complex_ gamma_trace(_gamma_ a) {

    return Csum4(a.c1.c1, a.c2.c2, a.c3.c3, a.c4.c4);
}

_complex_ gamma_trace2(_gamma_ a, _gamma_ b) {

    _gamma_ temp1;

    temp1 = gamma_product(a, b);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_complex_ gamma_trace3(_gamma_ a, _gamma_ b, _gamma_ c) {

    _gamma_ temp1;

    temp1 = gamma_product3(a, b, c);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_complex_ gamma_trace4(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d) {

    _gamma_ temp1;

    temp1 = gamma_product4(a, b, c, d);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_complex_ gamma_trace5(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e) {

    _gamma_ temp1;

    temp1 = gamma_product5(a, b, c, d, e);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_complex_ gamma_trace6(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f) {

    _gamma_ temp1;

    temp1 = gamma_product6(a, b, c, d, e, f);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_complex_ gamma_trace7(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f,
                       _gamma_ g) {

    _gamma_ temp1;

    temp1 = gamma_product7(a, b, c, d, e, f, g);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_complex_ gamma_trace8(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                       _gamma_ h) {

    _gamma_ temp1;

    temp1 = gamma_product8(a, b, c, d, e, f, g, h);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_complex_ gamma_trace9(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                       _gamma_ h, _gamma_ i) {

    _gamma_ temp1;

    temp1 = gamma_product9(a, b, c, d, e, f, g, h, i);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_complex_ gamma_trace10(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                        _gamma_ h, _gamma_ i, _gamma_ l) {

    _gamma_ temp1;

    temp1 = gamma_product10(a, b, c, d, e, f, g, h, i, l);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}
_complex_ gamma_trace11(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                        _gamma_ h, _gamma_ i, _gamma_ l, _gamma_ m) {

    _gamma_ temp1;

    temp1 = gamma_product11(a, b, c, d, e, f, g, h, i, l, m);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}
_complex_ gamma_trace12(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d, _gamma_ e, _gamma_ f, _gamma_ g,
                        _gamma_ h, _gamma_ i, _gamma_ l, _gamma_ m, _gamma_ n) {

    _gamma_ temp1;

    temp1 = gamma_product12(a, b, c, d, e, f, g, h, i, l, m, n);

    return Csum4(temp1.c1.c1, temp1.c2.c2, temp1.c3.c3, temp1.c4.c4);
}

_gamma_ gamma_sum(_gamma_ a, _gamma_ b) {

    _gamma_ c;

    c.c1.c1 = Csum2(a.c1.c1, b.c1.c1);
    c.c1.c2 = Csum2(a.c1.c2, b.c1.c2);
    c.c1.c3 = Csum2(a.c1.c3, b.c1.c3);
    c.c1.c4 = Csum2(a.c1.c4, b.c1.c4);
    c.c2.c1 = Csum2(a.c2.c1, b.c2.c1);
    c.c2.c2 = Csum2(a.c2.c2, b.c2.c2);
    c.c2.c3 = Csum2(a.c2.c3, b.c2.c3);
    c.c2.c4 = Csum2(a.c2.c4, b.c2.c4);
    c.c3.c1 = Csum2(a.c3.c1, b.c3.c1);
    c.c3.c2 = Csum2(a.c3.c2, b.c3.c2);
    c.c3.c3 = Csum2(a.c3.c3, b.c3.c3);
    c.c3.c4 = Csum2(a.c3.c4, b.c3.c4);
    c.c4.c1 = Csum2(a.c4.c1, b.c4.c1);
    c.c4.c2 = Csum2(a.c4.c2, b.c4.c2);
    c.c4.c3 = Csum2(a.c4.c3, b.c4.c3);
    c.c4.c4 = Csum2(a.c4.c4, b.c4.c4);

    return c;
}

_gamma_ gamma_sum3(_gamma_ a, _gamma_ b, _gamma_ c) {

    _gamma_ temp;

    temp = gamma_sum(a, b);

    return gamma_sum(temp, c);
}

_gamma_ gamma_sum4(_gamma_ a, _gamma_ b, _gamma_ c, _gamma_ d) {

    _gamma_ temp;

    temp = gamma_sum3(a, b, c);

    return gamma_sum(temp, d);
}
