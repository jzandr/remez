#include "impl.h"

void test_hydu_tan(void) {
    mpfr_prec_t prec = 100;
    tmp_t tmp;
    tmp_init(tmp, 64, 2 * prec);
    hydu_t x;
    hydu_t z;
    hydu_init(x, prec);
    hydu_init(z, prec);

    hydu_set_d(x, 1e-10, 1.0, 1.0, 0.0);

    //hydu_tan(z, x, tmp);
    hydu_tan_tail(z, x, tmp);

    hydu_dump(z);

    hydu_clear(x);
    hydu_clear(z);
    tmp_clear(tmp);
}

int main(void) {
    test_hydu_tan();
}
