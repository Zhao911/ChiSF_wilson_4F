#include <math.h>
#include <stdio.h>
#include "gV12.h"

static int checks, failures;
static void check(const char *label, _complex_ actual, _complex_ expected) {
    double error = hypot(actual.re - expected.re, actual.im - expected.im);
    ++checks;
    if (!isfinite(error) || error > 1e-11 * fmax(1, hypot(expected.re, expected.im))) {
        ++failures;
        fprintf(stderr, "FAIL %s: error %.17g\n", label, error);
    }
}

int main(void) {

    const _complex_ expected[4][2] = {{{0, 0}, {0, 0}},
                                      {{0, .4417395982447057}, {0, -.19380252941320583}},
                                      {{-.09328176937319996, 0}, {.20260904922756973, 0}},
                                      {{-.9258242623686748, 0}, {.028457270094918767, 0}}};
    _flavourC_ (*fn[2][2])(qdata, int, int, int) = {{gV12_5ab, gV12_7}, {lV12_5ab, lV12_7}};
    qdata d = {0};
    d.L = 4;
    d.T = 3;
    d.U = 5;
    d.m = -.015;
    d.csw = .8;
    d.zf = 1.07;
    d.ds = .6;
    d.theta = (_vector_){-.37, -.37, -.37};
    for (int spatial = 0; spatial < 2; ++spatial)
        for (d.f2 = 0; d.f2 < 2; ++d.f2)
            for (int diagram = 0; diagram < 2; ++diagram) {
                _flavourC_ serial = fn[spatial][diagram](d, 2, 1, 0), sum = {0};
                check("Fortran current diagram", Cdiff2(serial.u, serial.d),
                      expected[2 * spatial + d.f2][diagram]);
                for (int rank = 0; rank < 3; ++rank) {
                    _flavourC_ v = fn[spatial][diagram](d, 2, 3, rank);
                    sum.u = Csum2(sum.u, v.u);
                    sum.d = Csum2(sum.d, v.d);
                }
                check("forward uneven partition", sum.u, serial.u);
                check("backward uneven partition", sum.d, serial.d);
                _flavourC_ empty = fn[spatial][diagram](d, 2, 67, 0);
                check("forward empty rank", empty.u, (_complex_){0, 0});
                check("backward empty rank", empty.d, (_complex_){0, 0});
            }
    printf("Current contractions: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
