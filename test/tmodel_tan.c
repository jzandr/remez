#include "impl.h"

void test_cost_tan(unsigned long n, double x0) {
    mpfr_prec_t prec = 100;

    hydu_t x, y;
    hydu_init(x, prec);
    hydu_init(y, prec);

    hydu_set_d(x, x0, 1.0, 1.0, 0.0);

    assert(n > 0);
    mpfr_ptr *c = vec_init(n, prec);

    mpfr_set_zero(c[0], 0);
    for (unsigned long i = 1; i < n; i++) {
        mpfr_set_ui(c[1], 2 * i + 1, MPFR_RNDN);
    }

    mpfr_ptr *zeros = vec_init(n, 1);
    vec_zeros(zeros, n);

    tmp_t tmp;
    tmp_init(tmp, 64, 2 * prec);

    cont_frac_tan_rel_err(y, x, c, zeros, n, tmp);

    printf("x:\n");
    hydu_dump(x);

    printf("\ny:\n");
    hydu_dump(y);

    tmp_clear(tmp);
    vec_clear(zeros, n);
    vec_clear(c, n);
    hydu_clear(x);
    hydu_clear(y);
}

void test_call_hess(double *x0, double *c0, unsigned long n) {
    mpfr_prec_t prec = 100;

    mpfr_t f;
    mpfr_init2(f, prec);
    mpfr_ptr *g = vec_init(n, prec);
    mpfr_t *H = mat_init(n, prec);

    //mpfr_ptr *x = vec_init(n+1, prec);
    //vec_set_d(x, n+1, x0);

    assert(c0[0] < 1.0 && c0[0] > -1.0);
    mpfr_ptr *c = vec_init(n, prec);
    vec_set_d(c, n, c0);

    mpfr_t *Q = mat_init(n, prec);
    mat_eye(Q, n);
    mpfr_ptr **Q_view = mat_view_init(Q, n);

    //mpfr_ptr *zeros = vec_init(n+1, 1);
    //vec_zeros(zeros, n+1);

    //hydu_vec_t t;
    //hydu_vec_init(t, n+1, prec);

    //hydu_vec_t r;
    //hydu_vec_init(r, n+1, prec);

    args_tan_t args;
    args_tan_init(args, n, prec);
    vec_set_d(args->nodes, n+1, x0);

    tmp_t tmp;
    tmp_init(tmp, 64, 2 * prec);

    {
        printf("x:\n");
        vec_dump(args->nodes, n+1);
        printf("c:\n");
        vec_dump(c, n);

        //hess_tan(f, g, H, x, c, Q_view, zeros, t, r, n, tmp);
        hess_tan(f, g, H, c, Q_view, n, args, tmp);

        printf("\nf:\n");
        mpfr_printf("% Re\n", f);
        printf("g:\n");
        vec_dump(g, n);
        printf("H:\n");
        mat_dump(H, n);
    }

    {
        jacobi_sweep_balanced(H, Q, NULL, n, tmp);
        bunch(H, Q, NULL, n, tmp);
        printf("R:\n");
        mat_dump(H, n);
        printf("Q:\n");
        mat_dump(Q, n);
    }

    args_tan_clear(args, n);

    tmp_clear(tmp);
    //hydu_vec_clear(r, n+1);
    //hydu_vec_clear(t, n+1);
    //vec_clear(zeros, n+1);
    mat_view_clear(Q_view);
    mat_clear(Q, n);
    vec_clear(c, n);
    //vec_clear(x, n+1);
    mat_clear(H, n);
    vec_clear(g, n);
    mpfr_clear(f);
}

void test_test_cost_tan(void) {
    unsigned long n = 2;
    double x0 = 0.0123;
    test_cost_tan(n, x0);
}

void test_test_call_hess_1(void) {
    unsigned long n = 2;
    double x[3] = {0.0, 0.278, 0.393};
    double c[2] = {0.00007, 2.969};
    // https://www.desmos.com/calculator/5rxesvs8lc
    // https://www.desmos.com/calculator/trnvbuj18f
    test_call_hess(x, c, n);
}

int main(void) {
    //test_test_cost_tan();
    test_test_call_hess_1();
}
