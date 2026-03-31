#include "impl.h"

mpfr_t *mat_init(unsigned long n, mpfr_prec_t prec) {
    mpfr_t *A = malloc(n * n * sizeof (mpfr_t));
    assert(A != NULL);
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            mpfr_init2(A[i*n+j], prec);
        }
    }
    return A;
}

void mat_clear(mpfr_t *A, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            mpfr_clear(A[i*n+j]);
        }
    }
    free(A);
}

mpfr_ptr **mat_view_init(mpfr_t *A, unsigned long n) {
    mpfr_ptr *elements = malloc(n * n * sizeof (mpfr_ptr));
    mpfr_ptr **rows = malloc(n * sizeof (mpfr_ptr *));
    assert(elements != NULL);
    assert(rows != NULL);
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            elements[i*n+j] = A[i*n+j];
        }
    }
    for (unsigned long i = 0; i < n; i++) {
        rows[i] = &elements[i*n];
    }
    return rows;
}

void mat_view_clear(mpfr_ptr **rows) {
    mpfr_ptr *elements = *rows;
    free(elements);
    free(rows);
}

void mat_set_prec(mpfr_t *A, unsigned long n, mpfr_prec_t prec) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            mpfr_set_prec(A[i*n+j], prec);
        }
    }
}

void mat_prec_round(mpfr_t *A, unsigned long n, mpfr_prec_t prec) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            mpfr_prec_round(A[i*n+j], prec, MPFR_RNDN);
        }
    }
}

void mat_eye(mpfr_t *A, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            mpfr_set_ui(A[i*n+j], i == j ? 1u : 0u, MPFR_RNDN);
        }
    }
}

void mat_dump(const mpfr_t *A, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            mpfr_printf("% 14.6Re ", A[i*n+j]);
        }
        printf("\n");
    }
}

void mat_dump_T(const mpfr_t *A, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            mpfr_printf("% 14.6Re ", A[j*n+i]);
        }
        printf("\n");
    }
}

void mat_get_d(const mpfr_t *A, double *a, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            a[i*n+j] = mpfr_get_d(A[i*n+j], MPFR_RNDN);
        }
    }
}

void mat_set_d(mpfr_t *A, const double *a, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            mpfr_set_d(A[i*n+j], a[i*n+j], MPFR_RNDN);
        }
    }
}

void mat_save_as_row(const char *filename, const mpfr_t *A, unsigned long n) {
    double *a = malloc(n * n * sizeof (double));
    assert(a != NULL);
    mat_get_d(A, a, n);
    npy_save_mat_as_row(filename, a, n, n);
    free(a);
}

void mat_save_as_col(const char *filename, const mpfr_t *A, unsigned long n) {
    double *a = malloc(n * n * sizeof (double));
    assert(a != NULL);
    mat_get_d(A, a, n);
    npy_save_mat_as_col(filename, a, n, n);
    free(a);
}

void mat_sym_hilbert(mpfr_t *A, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            if (j >= i) {
                mpfr_set_ui(A[i*n+j], 1, MPFR_RNDN);
                mpfr_div_ui(A[i*n+j], A[i*n+j], 1 + i + j, MPFR_RNDN);
            } else {
                mpfr_set_nan(A[i*n+j]);
            }
        }
    }
}

void mat_sym_arange(mpfr_t *A, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            if (j >= i) {
                mpfr_set_ui(A[i*n+j], 1 + i + n * j, MPFR_RNDN);
            } else {
                mpfr_set_nan(A[i*n+j]);
            }
        }
    }
}
