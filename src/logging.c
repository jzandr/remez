#include "impl.h"

void logging_init(logging_ptr logging, unsigned long n) {
    logging->step = 0;
    logging->steps_max = n;
    logging->residual_min = malloc(n * sizeof (double));
    logging->residual_max = malloc(n * sizeof (double));
    logging->radius = malloc(n * sizeof (double));
    logging->rho = malloc(n * sizeof (double));
    logging->inner_iter = malloc(n * sizeof (unsigned long));
    logging->nodes_updated = malloc(n * sizeof (unsigned long));
    logging->variance = malloc(n * sizeof (double));
    logging->cond_R = malloc(n * sizeof (double));
    logging->cond_D = malloc(n * sizeof (double));
    assert(logging->residual_min != NULL);
    assert(logging->residual_max != NULL);
    assert(logging->radius != NULL);
    assert(logging->rho != NULL);
    assert(logging->inner_iter != NULL);
    assert(logging->nodes_updated != NULL);
    assert(logging->variance != NULL);
    assert(logging->cond_R != NULL);
    assert(logging->cond_D != NULL);
}

void logging_clear(logging_ptr logging) {
    free(logging->residual_min);
    free(logging->residual_max);
    free(logging->radius);
    free(logging->rho);
    free(logging->inner_iter);
    free(logging->nodes_updated);
    free(logging->variance);
    free(logging->cond_R);
    free(logging->cond_D);
    logging->step = 0;
    logging->steps_max = 0;
    logging->residual_min = NULL;
    logging->residual_max = NULL;
    logging->radius = NULL;
    logging->rho = NULL;
    logging->inner_iter = NULL;
    logging->nodes_updated = NULL;
    logging->variance = NULL;
    logging->cond_R = NULL;
    logging->cond_D = NULL;
}

void logging_save(logging_ptr logging, const char *filename) {
    unsigned long n = logging->step;
    double *table = malloc(9 * n * sizeof (double));
    assert(table != NULL);
    for (unsigned i = 0; i < n; i++) {
        table[0*n+i] = logging->residual_min[i];
        table[1*n+i] = logging->residual_max[i];
        table[2*n+i] = logging->radius[i];
        table[3*n+i] = logging->rho[i];
        table[4*n+i] = logging->inner_iter[i];
        table[5*n+i] = logging->nodes_updated[i];
        table[6*n+i] = logging->variance[i];
        table[7*n+i] = logging->cond_R[i];
        table[8*n+i] = logging->cond_D[i];
    }
    npy_save_mat_as_col(filename, table, n, 9);
    free(table);
}
