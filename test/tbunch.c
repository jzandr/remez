#include "impl.h"

void test_bunch(unsigned long n, unsigned long sweeps, bool do_bunch) {
    mpfr_prec_t prec = 200;

    mpfr_t *A = mat_init(n, prec);
    mat_sym_hilbert(A, n);
    //mat_sym_arange(A, n);
    //mpfr_set_ui(A[0][n-1], n*n, MPFR_RNDN);

    mpfr_t *Q = mat_init(n, prec);
    mat_eye(Q, n);

    tmp_t tmp;
    tmp_init(tmp, 16, 2*prec);

    printf("Before:\n");
    printf("A:\n");
    mat_dump_T(A, n);
    printf("Q:\n");
    mat_dump(Q, n);
    printf("\n");

    for (unsigned long i = 0; i < sweeps; i++) {
        //jacobi_sweep_cyclic(A, Q, NULL, n, tmp);
        //jacobi_sweep_maximum(A, Q, NULL, n, tmp);
        jacobi_sweep_balanced(A, Q, NULL, n, tmp);
    }

    if (do_bunch) {
        bunch(A, Q, NULL, n, tmp);
    }

    printf("After:\n");
    printf("A:\n");
    mat_dump_T(A, n);
    printf("Q:\n");
    mat_dump(Q, n);
    printf("\n");

    //mat_save_as_col("out/A.npy", A, n);
    //mat_save_as_row("out/Q.npy", Q, n);

    //printf("sizeof tmp_push: %zu\n", sizeof tmp_push(tmp, prec));
    //printf("sizeof mpfr_t: %zu\n", sizeof (mpfr_t));
    //printf("sizeof mpfr_ptr: %zu\n", sizeof (mpfr_ptr));

    tmp_clear(tmp);

    mat_clear(A, n);
    mat_clear(Q, n);
}

int main(void) {
    unsigned long n = 5;
    unsigned long sweeps = 0;
    bool do_bunch = true;
    test_bunch(n, sweeps, do_bunch);
}
