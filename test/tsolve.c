#include "impl.h"

void test_solve(unsigned long n, unsigned long sweeps) {
    mpfr_prec_t prec = 200;

    mpfr_t *A = mat_init(n, prec);
    mat_sym_hilbert(A, n);
    //mat_sym_arange(A, n);
    //mpfr_set_ui(A[0][n-1], n*n, MPFR_RNDN);

    mpfr_t *Q = mat_init(n, prec);
    mat_eye(Q, n);

    //mpfr_t tmp[TMP_COUNT];
    //for (int i = 0; i < TMP_COUNT; i++) {
    //    mpfr_init2(tmp[i], 2*prec);
    //}
    //unsigned long m = TMP_COUNT;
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

    bunch(A, Q, NULL, n, tmp);

    printf("After:\n");
    printf("A:\n");
    mat_dump_T(A, n);
    printf("Q:\n");
    mat_dump(Q, n);
    printf("\n");

    //mat_save_as_col("out/A.npy", A, n);
    //mat_save_as_row("out/Q.npy", Q, n);

    mpfr_ptr *x = vec_init(n, prec);
    mpfr_ptr *y = vec_init(n, prec);
    mpfr_ptr *z = vec_init(n, 2*prec);
    //vec_init(x, n, prec);
    //vec_init(y, n, prec);
    //vec_init(z, n, 2*prec);

    for (unsigned long i = 0; i < n; i++) {
        mpfr_set_ui(x[i], 1u, MPFR_RNDN);
    }

    printf("x:\n");
    vec_dump(x, n);

    solve(y, A, Q, x, z, n);

    printf("y:\n");
    vec_dump(y, n);

    apply(x, A, Q, y, z, n);

    printf("x:\n");
    vec_dump(x, n);

    vec_clear(x, n);
    vec_clear(y, n);
    vec_clear(z, n);
    //vec_free(x);
    //vec_free(y);
    //vec_free(z);

    //for (int i = 0; i < TMP_COUNT; i++) {
    //    mpfr_clear(tmp[i]);
    //}
    tmp_clear(tmp);

    mat_clear(A, n);
    mat_clear(Q, n);
}

int main(void) {
    unsigned long n = 5;
    unsigned long sweeps = 1;
    test_solve(n, sweeps);
}
