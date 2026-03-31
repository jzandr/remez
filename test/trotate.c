#include "impl.h"

void test_eigen_2x2(double a0, double b0, double d0, double x0, double y0) {
    mpfr_t a, d, b, s, p, t, x, y, u, v;
    mpfr_prec_t prec = 100;
    mpfr_inits2(prec, a, d, b, x, y, (mpfr_ptr) NULL);
    mpfr_inits2(2 * prec, s, p, t, u, v, (mpfr_ptr) NULL);

    mpfr_set_d(a, a0, MPFR_RNDN);
    mpfr_set_d(d, d0, MPFR_RNDN);
    mpfr_set_d(b, b0, MPFR_RNDN);
    mpfr_set_d(x, x0, MPFR_RNDN);
    mpfr_set_d(y, y0, MPFR_RNDN);

    mpfr_printf(" a: % Re\n", a);
    mpfr_printf(" d: % Re\n", d);
    mpfr_printf(" b: % Re\n", b);
    mpfr_printf(" s: % Re\n", s);
    mpfr_printf(" p: % Re\n", p);
    mpfr_printf(" t: % Re\n", t);

    eigen_2x2(a, b, d, s, p, t);
    printf("\n");

    mpfr_printf("d1: % Re\n", a);
    mpfr_printf("d2: % Re\n", d);
    mpfr_printf(" b: % Re\n", b);
    mpfr_printf(" s: % Re\n", s);
    mpfr_printf(" p: % Re\n", p);
    mpfr_printf(" t: % Re\n", t);

    printf("\n");

    mpfr_printf(" x: % Re\n", x);
    mpfr_printf(" y: % Re\n", y);

    rotate_2x2(x, y, s, p, u, v);
    printf("\n");

    mpfr_printf(" x: % Re\n", x);
    mpfr_printf(" y: % Re\n", y);

    mpfr_clears(a, d, b, x, y, s, p, t, u, v, (mpfr_ptr) NULL);
}

int main(void) {
    //test_eigen_2x2(0.0, 1.0, 0.0, 1.0, 0.0);
    //test_eigen_2x2(1.0, 1.0, 1.0, 1.0, 0.0);

    //test_eigen_2x2(3.0, 2.0, 6.0, 1.0, 0.0);
    //test_eigen_2x2(3.0, 2.0, 6.0, 0.0, 1.0);

    //H:
    //  3.602000e+03   8.000000e+02 
    //           nan   2.000000e+02
    test_eigen_2x2(3.602000e+03, 8.000000e+02, 2.000000e+02, 1.0, 0.0);
}
