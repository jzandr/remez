#include "impl.h"
#include "math.h"

// 2D Diagonal Problem:
// https://www.desmos.com/calculator/ohlbyd8nfd

void test_diagonal(double *s0, double *d0, double *g0, unsigned long n, double radius0) {
    mpfr_prec_t prec = 100;
    mpfr_ptr *s = vec_init(n, prec);
    mpfr_ptr *d = vec_init(n, prec);
    mpfr_ptr *g = vec_init(n, prec);
    mpfr_ptr *z = vec_init(n, 2*prec);
    vec_set_d(d, n, d0);
    vec_set_d(g, n, g0);

    mpfr_t radius;
    mpfr_init2(radius, prec);
    mpfr_set_d(radius, radius0, MPFR_RNDN);

    unsigned long maxiter = 50;

    //TMP_DECL_INIT(tmp, m, 2*prec);
    tmp_t tmp;
    tmp_init(tmp, 16, 2*prec);

    diagonal_problem(s, d, g, z, n, radius, maxiter, tmp);

    vec_dump(s, n);
    vec_get_d(s, n, s0);

    //TMP_CLEAR(tmp);
    tmp_clear(tmp);
    mpfr_clear(radius);
    vec_clear(s, n);
    vec_clear(d, n);
    vec_clear(g, n);
    vec_clear(z, n);
}


void test_1(void) {
    double radius = 2.25;
    double d[] = {-1, 1, 1, 1};
    double g[] = { 0, 1, 1, 1};
    double s[4];

    unsigned long n = 4;
    test_diagonal(s, d, g, n, radius);
}


void test_case_hard(void) {
    printf("Test case hard:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {-0.658, 1.045};
    double g[2] = {0.0, 0.766};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    // There are two possible solutions in the hard case
    assert(fabs(s[0] -  0.8931321) < 0.5e-7 || fabs(s[0] - -0.8931321) < 0.5e-7);
    assert(fabs(s[1] - -0.4497945) < 0.5e-7);
    printf("\n");
}

void test_case_almost_hard(void) {
    printf("Test case almost hard:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {-0.405, 0.247};
    double g[2] = {0.0, 0.766};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    assert(fabs(s[0] - -0.) < 0.5e-7);
    assert(fabs(s[1] - -1.) < 0.5e-7);
    printf("\n");
}

void test_case_general_indef(void) {
    printf("Test case general indefinite:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {-0.658, 1.045};
    double g[2] = {0.138, 0.766};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    assert(fabs(s[0] - -0.9107117) < 0.5e-7);
    assert(fabs(s[1] - -0.4130427) < 0.5e-7);
    printf("\n");
}

void test_case_general_spd(void) {
    printf("Test case general positive definite:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {0.263, 0.567};
    double g[2] = {0.323, -0.406};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    assert(fabs(s[0] - -0.8148480) < 0.5e-7);
    assert(fabs(s[1] -  0.5796746) < 0.5e-7);
    printf("\n");
}

void test_case_interior(void) {
    printf("Test case interior:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {0.9, 1.232};
    double g[2] = {0.347, -0.583};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    assert(fabs(s[0] - -0.3855556) < 0.5e-7);
    assert(fabs(s[1] -  0.4732143) < 0.5e-7);
    printf("\n");
}

void test_case_easy_pos(void) {
    printf("Test case easy positive:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {1.0, 1.0};
    double g[2] = {-1.136, 0.453};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    assert(fabs(s[0] -  0.9288709) < 0.5e-7);
    assert(fabs(s[1] - -0.3704036) < 0.5e-7);
    printf("\n");
}

void test_case_easy_neg(void) {
    printf("Test case easy negative:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {-1.0, -1.0};
    double g[2] = {-1.136, 0.453};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    assert(fabs(s[0] -  0.9288709) < 0.5e-7);
    assert(fabs(s[1] - -0.3704036) < 0.5e-7);
    printf("\n");
}

void test_case_easy_zero(void) {
    printf("Test case easy zero:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {0.0, 0.0};
    double g[2] = {-1.136, 0.453};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    assert(fabs(s[0] -  0.9288709) < 0.5e-7);
    assert(fabs(s[1] - -0.3704036) < 0.5e-7);
    printf("\n");
}

void test_case_small_gn(void) {
    printf("Test case small gn:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {-1.0, 1.0};
    double g[2] = {1e-200, 1.0};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    assert(fabs(s[0] - -0.8660254) < 0.5e-7);
    assert(fabs(s[1] - -0.5000000) < 0.5e-7);
    printf("\n");
}

void test_case_all_zero(void) {
    printf("Test case all zero:\n");
    unsigned long n = 2;
    double radius = 1.0;
    double d[2] = {0.0, 0.0};
    double g[2] = {0.0, 0.0};
    double s[2];
    test_diagonal(s, d, g, n, radius);
    // Any vector with norm(s) <= 1 is a solution.
    // The algorithm always gives an s with norm(s) = 1.
    assert(fabs(s[0] - 1.0) < 0.5e-7);
    assert(fabs(s[1] - 0.0) < 0.5e-7);
    printf("\n");
}

int main(void) {
    //test_1();

    test_case_hard();
    test_case_almost_hard();
    test_case_general_indef();
    test_case_general_spd();
    test_case_interior();
    test_case_easy_pos();
    test_case_easy_neg();
    test_case_easy_zero();
    test_case_small_gn();
    test_case_all_zero();
    printf("All tests passed.\n");
}
