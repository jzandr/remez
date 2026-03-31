#include "impl.h"

mpfr_ptr *vec_init(unsigned long n, mpfr_prec_t prec) {
    mpfr_t *storage = malloc(n * sizeof (mpfr_t));
    mpfr_ptr *x = malloc(n * sizeof (mpfr_ptr));
    assert(storage != NULL);
    assert(x != NULL);
    for (unsigned long i = 0; i < n; i++) {
        x[i] = storage[i];
    }
    for (unsigned long i = 0; i < n; i++) {
        mpfr_init2(x[i], prec);
    }
    return x;
}

void vec_clear(mpfr_ptr *x, unsigned long n) {
    for (unsigned long i = 0; i < n; ++i) {
        mpfr_clear(x[i]);
    }
    mpfr_t *storage = (mpfr_t *) *x;
    free(x);
    free(storage);
}

void vec_zeros(mpfr_ptr *x, unsigned long n) {
    for (unsigned long i = 0; i < n; ++i) {
        mpfr_set_zero(x[i], 0);
    }
}

void vec_set_prec(mpfr_ptr *x, unsigned long n, mpfr_prec_t prec) {
    for (unsigned long i = 0; i < n; ++i) {
        mpfr_set_prec(x[i], prec);
    }
}

void vec_prec_round(mpfr_ptr *x, unsigned long n, mpfr_prec_t prec) {
    for (unsigned long i = 0; i < n; ++i) {
        mpfr_prec_round(x[i], prec, MPFR_RNDN);
    }
}

void vec_dump(mpfr_ptr *x, unsigned long n) {
    for (unsigned long i = 0; i < n; ++i) {
        mpfr_printf("% 14.6Re ", x[i]);
    }
    printf("\n");
}

void vec_dump_T(mpfr_ptr *x, unsigned long n) {
    for (unsigned long i = 0; i < n; ++i) {
        mpfr_printf("% 14.6Re\n", x[i]);
    }
}

void vec_get_d(mpfr_ptr *x, unsigned long n, double *a) {
    for (unsigned long i = 0; i < n; ++i) {
        a[i] = mpfr_get_d(x[i], MPFR_RNDN);
    }
}

void vec_set_d(mpfr_ptr *x, unsigned long n, const double *a) {
    for (unsigned long i = 0; i < n; ++i) {
        mpfr_set_d(x[i], a[i], MPFR_RNDN);
    }
}

void vec_save(const char *filename, mpfr_ptr *x, unsigned long n) {
    double *a = malloc(n * sizeof (double));
    assert(a != NULL);
    vec_get_d(x, n, a);
    npy_save_vec(filename, a, n);
    free(a);
}
