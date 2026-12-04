#include "input.h"
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <mpi.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const char *name;
    int *value;
    int min, max;
} IntegerField;

typedef struct {
    const char *name;
    double *value;
} RealField;

static void fail_input(size_t line, const char *reason) {
    fprintf(stderr, "Input line %zu: %s\n", line, reason);
    MPI_Abort(MPI_COMM_WORLD, 1);
    exit(EXIT_FAILURE);
}

void read_parameters(FILE *input, qdata *d, int rank) {
    *d = (qdata){.zf = 1,
                 .ds = 0.5,
                 .csw = 1,
                 .diag_g = 1,
                 .bil = 1,
                 .corr_type = 1,
                 .k_dir = 1,
                 .f1 = 1,
                 .f2 = 1,
                 .f3 = 1,
                 .f4 = 1};
    double legacy_mc = 0;
    RealField reals[] = {{"m0", &d->m},    {"mc", &legacy_mc}, {"theta", &d->theta.x},
                         {"csw", &d->csw}, {"zf", &d->zf},     {"ds", &d->ds}};
    IntegerField ints[] = {{"L", &d->L, 4, INT_MAX - 1},
                           {"read_f", &d->read_f, 0, 1},
                           {"diag_g", &d->diag_g, 0, 1},
                           {"comp_par", &d->comp_par, 0, 1},
                           {"g1", &d->comp_g1, 0, 1},
                           {"l1", &d->comp_l1, 0, 1},
                           {"gX", &d->comp_gX, 0, 1},
                           {"gV", &d->comp_gV, 0, 1},
                           {"lV", &d->comp_lV, 0, 1},
                           {"GA", &d->comp_GA, 0, 1},
                           {"GB", &d->comp_GB, 0, 1},
                           {"GkA", &d->comp_GkA, 0, 1},
                           {"GkB", &d->comp_GkB, 0, 1},
                           {"k_dir", &d->k_dir, 1, 3},
                           {"corr_type", &d->corr_type, 1, 16},
                           {"bil_type", &d->bil, 1, 4},
                           {"flav1", &d->f1, 1, 2},
                           {"flav2", &d->f2, 1, 2},
                           {"flav3", &d->f3, 1, 2},
                           {"flav4", &d->f4, 1, 2}};
    if (rank == 0) {
        char line[1024];
        size_t n = 0;
        while (fgets(line, sizeof line, input)) {
            ++n;
            if (!strchr(line, '\n') && !feof(input))
                fail_input(n, "line too long");
            line[strcspn(line, "#/")] = '\0';
            char *key = strtok(line, "= \t\r\n");
            if (!key || key[0] == '[')
                continue;
            char *value = strtok(NULL, "= \t\r\n");
            if (!value || strtok(NULL, "= \t\r\n"))
                fail_input(n, "expected a key and one value");
            if (!strcmp(key, "gauge_action") || !strcmp(key, "G_act")) {
                if (strcmp(value, "wilson") && strcmp(value, "1"))
                    fail_input(n, "expected Wilson action");
                continue;
            }
            int matched = 0;
            char *end;
            for (size_t i = 0; i < sizeof ints / sizeof *ints; ++i) {
                if (strcmp(key, ints[i].name))
                    continue;
                errno = 0;
                long x = strtol(value, &end, 10);
                if (errno || *end || x < ints[i].min || x > ints[i].max)
                    fail_input(n, key);
                *ints[i].value = (int)x;
                matched = 1;
            }
            for (size_t i = 0; i < sizeof reals / sizeof *reals; ++i) {
                if (strcmp(key, reals[i].name))
                    continue;
                errno = 0;
                double x = strtod(value, &end);
                if (errno || *end || !isfinite(x))
                    fail_input(n, key);
                *reals[i].value = x;
                matched = 1;
            }
            if (!matched)
                fail_input(n, key);
        }
        if (ferror(input))
            fail_input(n, "read error");
        if (!d->L || d->L > INT_MAX / d->L / d->L)
            fail_input(n, "missing or unsupported lattice size");
    }
    for (size_t i = 0; i < sizeof ints / sizeof *ints; ++i)
        MPI_Bcast(ints[i].value, 1, MPI_INT, 0, MPI_COMM_WORLD);
    for (size_t i = 0; i < sizeof reals / sizeof *reals; ++i)
        MPI_Bcast(reals[i].value, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    d->T = d->L - 1;
    d->U = d->L + 1;
    d->theta.y = d->theta.z = d->theta.x;
    --d->f1;
    --d->f2;
    --d->f3;
    --d->f4;
}
