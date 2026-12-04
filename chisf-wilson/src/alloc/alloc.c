#define ALLOC_C

#include <stdlib.h>
#include <alloc.h>

_complex_ **calloc2(int N1, int N2) {
    _complex_ **p;
    p = calloc((size_t)N1, sizeof(p[0]));
    if (p == NULL)
        return NULL;
    p[0] = calloc((size_t)N1 * (size_t)N2, sizeof(p[0][0]));
    if (p[0] == NULL) {
        free(p);
        return NULL;
    }
    for (int i = 0; i < N1; i++) {
        p[i] = p[0] + (size_t)i * (size_t)N2;
    }
    return p;
}

void free2(_complex_ **p) {
    if (p == NULL)
        return;
    free(p[0]);
    free(p);
}

void allocate2GF(qdata dat, _gamma_ (**aptr)[dat.U][2]) {
    *aptr = calloc((size_t)dat.U, sizeof(**aptr));
}

void allocateG2(qdata dat, _gamma_ (**aptr)[dat.U]) {
    *aptr = calloc((size_t)dat.U, sizeof(**aptr));
}

void allocate2D(qdata dat, _complex_ (**aptr)[4][dat.L][dat.L]) {
    *aptr = calloc(4, sizeof(**aptr));
}

_complex_ ***calloc3(int N1, int N2, int N3) {
    _complex_ ***p;
    p = calloc((size_t)N1, sizeof(p[0]));
    if (p == NULL)
        return NULL;
    p[0] = calloc((size_t)N1 * (size_t)N2, sizeof(p[0][0]));
    if (p[0] == NULL) {
        free(p);
        return NULL;
    }
    p[0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3, sizeof(p[0][0][0]));
    if (p[0][0] == NULL) {
        free(p[0]);
        free(p);
        return NULL;
    }
    for (int i = 0; i < N1; i++) {
        p[i] = p[0] + (size_t)i * (size_t)N2;
        for (int j = 0; j < N2; j++) {
            p[i][j] = p[0][0] + ((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3;
        }
    }
    return p;
}

void free3(_complex_ ***p) {
    if (p == NULL)
        return;
    free(p[0][0]);
    free(p[0]);
    free(p);
}

_complex_ ****calloc4(int N1, int N2, int N3, int N4) {
    _complex_ ****p;
    p = calloc((size_t)N1, sizeof(p[0]));
    if (p == NULL)
        return NULL;
    p[0] = calloc((size_t)N1 * (size_t)N2, sizeof(p[0][0]));
    if (p[0] == NULL) {
        free(p);
        return NULL;
    }
    p[0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3, sizeof(p[0][0][0]));
    if (p[0][0] == NULL) {
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4, sizeof(p[0][0][0][0]));
    if (p[0][0][0] == NULL) {
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    for (int i = 0; i < N1; i++) {
        p[i] = p[0] + (size_t)i * (size_t)N2;
        for (int j = 0; j < N2; j++) {
            p[i][j] = p[0][0] + ((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3;
            for (int k = 0; k < N3; k++) {
                p[i][j][k] =
                    p[0][0][0] +
                    (((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) * (size_t)N4;
            }
        }
    }
    return p;
}

void free4(_complex_ ****p) {
    if (p == NULL)
        return;
    free(p[0][0][0]);
    free(p[0][0]);
    free(p[0]);
    free(p);
}

_gamma_ *****calloc5(int N1, int N2, int N3, int N4, int N5) {
    _gamma_ *****p;
    p = calloc((size_t)N1, sizeof(p[0]));
    if (p == NULL)
        return NULL;
    p[0] = calloc((size_t)N1 * (size_t)N2, sizeof(p[0][0]));
    if (p[0] == NULL) {
        free(p);
        return NULL;
    }
    p[0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3, sizeof(p[0][0][0]));
    if (p[0][0] == NULL) {
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4, sizeof(p[0][0][0][0]));
    if (p[0][0][0] == NULL) {
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5,
                           sizeof(p[0][0][0][0][0]));
    if (p[0][0][0][0] == NULL) {
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    for (int i = 0; i < N1; i++) {
        p[i] = p[0] + (size_t)i * (size_t)N2;
        for (int j = 0; j < N2; j++) {
            p[i][j] = p[0][0] + ((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3;
            for (int k = 0; k < N3; k++) {
                p[i][j][k] =
                    p[0][0][0] +
                    (((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) * (size_t)N4;
                for (int l = 0; l < N4; l++) {
                    p[i][j][k][l] =
                        p[0][0][0][0] +
                        ((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                             (size_t)N4 +
                         (size_t)l) *
                            (size_t)N5;
                }
            }
        }
    }
    return p;
}

void allocate5(qdata dat, _gamma_ (**aptr)[dat.L][dat.L][dat.U][dat.U]) {
    *aptr = calloc((size_t)dat.L, sizeof(**aptr));
}

void free5(_gamma_ *****p) {
    if (p == NULL)
        return;
    free(p[0][0][0][0]);
    free(p[0][0][0]);
    free(p[0][0]);
    free(p[0]);
    free(p);
}

_gammaF_ *****calloc5F(int N1, int N2, int N3, int N4, int N5) {
    _gammaF_ *****p;
    p = calloc((size_t)N1, sizeof(p[0]));
    if (p == NULL)
        return NULL;
    p[0] = calloc((size_t)N1 * (size_t)N2, sizeof(p[0][0]));
    if (p[0] == NULL) {
        free(p);
        return NULL;
    }
    p[0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3, sizeof(p[0][0][0]));
    if (p[0][0] == NULL) {
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4, sizeof(p[0][0][0][0]));
    if (p[0][0][0] == NULL) {
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5,
                           sizeof(p[0][0][0][0][0]));
    if (p[0][0][0][0] == NULL) {
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    for (int i = 0; i < N1; i++) {
        p[i] = p[0] + (size_t)i * (size_t)N2;
        for (int j = 0; j < N2; j++) {
            p[i][j] = p[0][0] + ((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3;
            for (int k = 0; k < N3; k++) {
                p[i][j][k] =
                    p[0][0][0] +
                    (((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) * (size_t)N4;
                for (int l = 0; l < N4; l++) {
                    p[i][j][k][l] =
                        p[0][0][0][0] +
                        ((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                             (size_t)N4 +
                         (size_t)l) *
                            (size_t)N5;
                }
            }
        }
    }
    return p;
}

void free5F(_gammaF_ *****p) {
    if (p == NULL)
        return;
    free(p[0][0][0][0]);
    free(p[0][0][0]);
    free(p[0][0]);
    free(p[0]);
    free(p);
}

void allocate5F(qdata dat, _gammaF_ (**aptr)[dat.L][dat.L][dat.U][dat.U]) {
    *aptr = calloc((size_t)dat.L, sizeof(**aptr));
}

double ******calloc6D(int N1, int N2, int N3, int N4, int N5, int N6) {
    double ******p;
    p = calloc((size_t)N1, sizeof(p[0]));
    if (p == NULL)
        return NULL;
    p[0] = calloc((size_t)N1 * (size_t)N2, sizeof(p[0][0]));
    if (p[0] == NULL) {
        free(p);
        return NULL;
    }
    p[0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3, sizeof(p[0][0][0]));
    if (p[0][0] == NULL) {
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4, sizeof(p[0][0][0][0]));
    if (p[0][0][0] == NULL) {
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5,
                           sizeof(p[0][0][0][0][0]));
    if (p[0][0][0][0] == NULL) {
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0][0] =
        calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5 * (size_t)N6,
               sizeof(p[0][0][0][0][0][0]));
    if (p[0][0][0][0][0] == NULL) {
        free(p[0][0][0][0]);
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    for (int i = 0; i < N1; i++) {
        p[i] = p[0] + (size_t)i * (size_t)N2;
        for (int j = 0; j < N2; j++) {
            p[i][j] = p[0][0] + ((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3;
            for (int k = 0; k < N3; k++) {
                p[i][j][k] =
                    p[0][0][0] +
                    (((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) * (size_t)N4;
                for (int l = 0; l < N4; l++) {
                    p[i][j][k][l] =
                        p[0][0][0][0] +
                        ((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                             (size_t)N4 +
                         (size_t)l) *
                            (size_t)N5;
                    for (int m = 0; m < N5; m++) {
                        p[i][j][k][l][m] =
                            p[0][0][0][0][0] +
                            (((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                                  (size_t)N4 +
                              (size_t)l) *
                                 (size_t)N5 +
                             (size_t)m) *
                                (size_t)N6;
                    }
                }
            }
        }
    }
    return p;
}

void allocate6D(qdata dat, double (**aptr)[dat.L][dat.L][dat.L][dat.L][4]) {
    *aptr = calloc((size_t)dat.L, sizeof(**aptr));
}

void free6D(double ******p) {
    if (p == NULL)
        return;
    free(p[0][0][0][0][0]);
    free(p[0][0][0][0]);
    free(p[0][0][0]);
    free(p[0][0]);
    free(p[0]);
    free(p);
}

_gamma_ *******calloc7(int N1, int N2, int N3, int N4, int N5, int N6, int N7) {
    _gamma_ *******p;
    p = calloc((size_t)N1, sizeof(p[0]));
    if (p == NULL)
        return NULL;
    p[0] = calloc((size_t)N1 * (size_t)N2, sizeof(p[0][0]));
    if (p[0] == NULL) {
        free(p);
        return NULL;
    }
    p[0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3, sizeof(p[0][0][0]));
    if (p[0][0] == NULL) {
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4, sizeof(p[0][0][0][0]));
    if (p[0][0][0] == NULL) {
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5,
                           sizeof(p[0][0][0][0][0]));
    if (p[0][0][0][0] == NULL) {
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0][0] =
        calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5 * (size_t)N6,
               sizeof(p[0][0][0][0][0][0]));
    if (p[0][0][0][0][0] == NULL) {
        free(p[0][0][0][0]);
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5 *
                                     (size_t)N6 * (size_t)N7,
                                 sizeof(p[0][0][0][0][0][0][0]));
    if (p[0][0][0][0][0][0] == NULL) {
        free(p[0][0][0][0][0]);
        free(p[0][0][0][0]);
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    for (int i = 0; i < N1; i++) {
        p[i] = p[0] + (size_t)i * (size_t)N2;
        for (int j = 0; j < N2; j++) {
            p[i][j] = p[0][0] + ((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3;
            for (int k = 0; k < N3; k++) {
                p[i][j][k] =
                    p[0][0][0] +
                    (((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) * (size_t)N4;
                for (int l = 0; l < N4; l++) {
                    p[i][j][k][l] =
                        p[0][0][0][0] +
                        ((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                             (size_t)N4 +
                         (size_t)l) *
                            (size_t)N5;
                    for (int m = 0; m < N5; m++) {
                        p[i][j][k][l][m] =
                            p[0][0][0][0][0] +
                            (((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                                  (size_t)N4 +
                              (size_t)l) *
                                 (size_t)N5 +
                             (size_t)m) *
                                (size_t)N6;
                        for (int n = 0; n < N6; n++) {
                            p[i][j][k][l][m][n] =
                                p[0][0][0][0][0][0] +
                                ((((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                                       (size_t)N4 +
                                   (size_t)l) *
                                      (size_t)N5 +
                                  (size_t)m) *
                                     (size_t)N6 +
                                 (size_t)n) *
                                    (size_t)N7;
                        }
                    }
                }
            }
        }
    }
    return p;
}

void free7(_gamma_ *******p) {
    if (p == NULL)
        return;
    free(p[0][0][0][0][0][0]);
    free(p[0][0][0][0][0]);
    free(p[0][0][0][0]);
    free(p[0][0][0]);
    free(p[0][0]);
    free(p[0]);
    free(p);
}

_gamma_ ********calloc8(int N1, int N2, int N3, int N4, int N5, int N6, int N7, int N8) {
    _gamma_ ********p;
    p = calloc((size_t)N1, sizeof(p[0]));
    if (p == NULL)
        return NULL;
    p[0] = calloc((size_t)N1 * (size_t)N2, sizeof(p[0][0]));
    if (p[0] == NULL) {
        free(p);
        return NULL;
    }
    p[0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3, sizeof(p[0][0][0]));
    if (p[0][0] == NULL) {
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4, sizeof(p[0][0][0][0]));
    if (p[0][0][0] == NULL) {
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5,
                           sizeof(p[0][0][0][0][0]));
    if (p[0][0][0][0] == NULL) {
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0][0] =
        calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5 * (size_t)N6,
               sizeof(p[0][0][0][0][0][0]));
    if (p[0][0][0][0][0] == NULL) {
        free(p[0][0][0][0]);
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5 *
                                     (size_t)N6 * (size_t)N7,
                                 sizeof(p[0][0][0][0][0][0][0]));
    if (p[0][0][0][0][0][0] == NULL) {
        free(p[0][0][0][0][0]);
        free(p[0][0][0][0]);
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    p[0][0][0][0][0][0][0] = calloc((size_t)N1 * (size_t)N2 * (size_t)N3 * (size_t)N4 * (size_t)N5 *
                                        (size_t)N6 * (size_t)N7 * (size_t)N8,
                                    sizeof(p[0][0][0][0][0][0][0][0]));
    if (p[0][0][0][0][0][0][0] == NULL) {
        free(p[0][0][0][0][0][0]);
        free(p[0][0][0][0][0]);
        free(p[0][0][0][0]);
        free(p[0][0][0]);
        free(p[0][0]);
        free(p[0]);
        free(p);
        return NULL;
    }
    for (int i = 0; i < N1; i++) {
        p[i] = p[0] + (size_t)i * (size_t)N2;
        for (int j = 0; j < N2; j++) {
            p[i][j] = p[0][0] + ((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3;
            for (int k = 0; k < N3; k++) {
                p[i][j][k] =
                    p[0][0][0] +
                    (((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) * (size_t)N4;
                for (int l = 0; l < N4; l++) {
                    p[i][j][k][l] =
                        p[0][0][0][0] +
                        ((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                             (size_t)N4 +
                         (size_t)l) *
                            (size_t)N5;
                    for (int m = 0; m < N5; m++) {
                        p[i][j][k][l][m] =
                            p[0][0][0][0][0] +
                            (((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                                  (size_t)N4 +
                              (size_t)l) *
                                 (size_t)N5 +
                             (size_t)m) *
                                (size_t)N6;
                        for (int n = 0; n < N6; n++) {
                            p[i][j][k][l][m][n] =
                                p[0][0][0][0][0][0] +
                                ((((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 + (size_t)k) *
                                       (size_t)N4 +
                                   (size_t)l) *
                                      (size_t)N5 +
                                  (size_t)m) *
                                     (size_t)N6 +
                                 (size_t)n) *
                                    (size_t)N7;
                            for (int o = 0; o < N7; o++) {
                                p[i][j][k][l][m][n][o] =
                                    p[0][0][0][0][0][0][0] +
                                    (((((((size_t)i * (size_t)N2 + (size_t)j) * (size_t)N3 +
                                         (size_t)k) *
                                            (size_t)N4 +
                                        (size_t)l) *
                                           (size_t)N5 +
                                       (size_t)m) *
                                          (size_t)N6 +
                                      (size_t)n) *
                                         (size_t)N7 +
                                     (size_t)o) *
                                        (size_t)N8;
                            }
                        }
                    }
                }
            }
        }
    }
    return p;
}

void free8(_gamma_ ********p) {
    if (p == NULL)
        return;
    free(p[0][0][0][0][0][0][0]);
    free(p[0][0][0][0][0][0]);
    free(p[0][0][0][0][0]);
    free(p[0][0][0][0]);
    free(p[0][0][0]);
    free(p[0][0]);
    free(p[0]);
    free(p);
}

_gamma_ ********alloc8(int N1, int N2, int N3, int N4, int N5, int N6, int N7, int N8) {
    return calloc8(N1, N2, N3, N4, N5, N6, N7, N8);
}
