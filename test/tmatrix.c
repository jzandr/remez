#include "impl.h"

void test_1(void) {
    unsigned long n = 5;
    mpfr_prec_t prec = 200;

    mpfr_t *A = mat_init(n, prec);

    //mat_eye(A, n);
    mat_sym_hilbert(A, n);
    //mat_sym_arange(A, n);

    //mat_dump_T(A, n);
    mat_dump(A, n);

    mat_clear(A, n);
}

int main(void) {
    test_1();
}
