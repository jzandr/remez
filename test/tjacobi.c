#include "impl.h"

void test_sweep(unsigned long n) {
    mpfr_prec_t prec = 200;

    mpfr_t *A = mat_init(n, prec);
    //mat_eye(A, n);
    mat_sym_hilbert(A, n);
    //mat_sym_arange(A, n);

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

    //jacobi_sweep_cyclic(A, Q, NULL, n, tmp);
    //jacobi_sweep_maximum(A, Q, NULL, n, tmp);
    jacobi_sweep_balanced(A, Q, NULL, n, tmp);

    printf("After:\n");
    printf("A:\n");
    mat_dump_T(A, n);
    printf("Q:\n");
    mat_dump(Q, n);
    printf("\n");

    //for (int i = 0; i < TMP_COUNT; i++) {
    //    mpfr_clear(tmp[i]);
    //}
    tmp_clear(tmp);

    mat_clear(A, n);
    mat_clear(Q, n);
}

int main(void) {
    test_sweep(3);
}
