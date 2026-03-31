#include "impl.h"

void test_hydu(void) {
    mpfr_prec_t prec = 100;

    hydu_t x;
    hydu_init(x, prec);

    tmp_t tmp;
    tmp_init(tmp, 16, 2 * prec);

    hydu_t y;
    //hydu_init(y, prec);
    hydu_tmp_push(y, tmp, prec);

    hydu_set_d(x, 16, 1, 1, 0);

    //hydu_neg(x, x);
    //hydu_add(x, x, x);
    //hydu_sub(x, x, x);
    //hydu_sqr(x, x, tmp);
    //hydu_mul(x, x, x, tmp);
    //hydu_div(x, x, x, tmp);
    hydu_sqrt(x, x, tmp);

    hydu_dump(x);

    hydu_tmp_pop(tmp, y);
    tmp_clear(tmp);

    hydu_clear(x);
    //hydu_clear(y);
}

int main(void) {
    test_hydu();
}
