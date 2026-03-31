#include "impl.h"

void hydu_tan(hydu_ptr z, const hydu_ptr x, tmp_ptr tmp) {
    mpfr_prec_t prec = hydu_get_prec(z);
    mpfr_ptr z0 = tmp_push(tmp, 2 * prec);
    mpfr_ptr u = tmp_push(tmp, 2 * prec);
    mpfr_ptr v = tmp_push(tmp, 2 * prec);

    mpfr_tan(z0, x->_0, MPFR_RNDN);
    mpfr_sqr(u, z0, MPFR_RNDN);
    mpfr_add_ui(u, u, 1u, MPFR_RNDN);

    mpfr_mul(v, x->_1, x->_2, MPFR_RNDN);
    mpfr_mul_2ui(v, v, 1u, MPFR_RNDN);
    mpfr_mul(v, v, z0, MPFR_RNDN);
    mpfr_add(v, v, x->_3, MPFR_RNDN);

    mpfr_set(z->_0, z0, MPFR_RNDN);
    mpfr_mul(z->_1, u, x->_1, MPFR_RNDN);
    mpfr_mul(z->_2, u, x->_2, MPFR_RNDN);
    mpfr_mul(z->_3, u, v, MPFR_RNDN);

    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
    tmp_pop(tmp, z0);
}

// x/tan(x) - 1
void hydu_tan_tail(hydu_ptr z, const hydu_ptr x, tmp_ptr tmp) {
    // Increase precision.
    // In the worst case the last third of the significant of z{0,1,3} may
    // be garbage.
    // So increase precision by 3/2 plus some constant extra.
    mpfr_prec_t prec_old = hydu_get_prec(z);
    mpfr_prec_t prec_new = prec_old + (prec_old + 1) / 2 + 64;
    //printf("prec old: %ld\nprec new: %ld\n", prec_old, prec_new);

    mpfr_ptr z0 = tmp_push(tmp, prec_new);
    mpfr_ptr z1 = tmp_push(tmp, prec_new);
    mpfr_ptr z2 = tmp_push(tmp, prec_new);
    mpfr_ptr z3 = tmp_push(tmp, prec_new);

    mpfr_ptr x0 = x->_0;
    mpfr_ptr x1 = x->_1;
    mpfr_ptr x2 = x->_2;
    mpfr_ptr x3 = x->_3;

    // No high precision required for error bounds.
    MPFR_DECL_INIT(rel_err_cancel, 64);
    MPFR_DECL_INIT(rel_err_trunc, 64);

    // rel_err_cancel := 3 * 2^(-p) / x^2
    // where p = precision(z0)
    // Note the rounding, this gurantees a strict upper bound.
    mpfr_set_ui_2exp(rel_err_cancel, 1u, -mpfr_get_prec(z0), MPFR_RNDN);
    mpfr_sqr(rel_err_trunc, x0, MPFR_RNDD);
    mpfr_div(rel_err_cancel, rel_err_cancel, rel_err_trunc, MPFR_RNDU);
    mpfr_mul_ui(rel_err_cancel, rel_err_cancel, 3u, MPFR_RNDU);

    // rel_err_trunc := 2/315 * x^4
    mpfr_sqr(rel_err_trunc, x0, MPFR_RNDU);
    mpfr_sqr(rel_err_trunc, rel_err_trunc, MPFR_RNDU);
    mpfr_mul_2ui(rel_err_trunc, rel_err_trunc, 1u, MPFR_RNDN);
    mpfr_div_ui(rel_err_trunc, rel_err_trunc, 315u, MPFR_RNDU);

    bool z2_is_sqr_x = false;
    bool z3_is_tan_x = false;

    // z0 := x/tan(x) - 1
    if (mpfr_lessequal_p(rel_err_trunc, rel_err_cancel)) {
        //printf("z0: small\n");
        // z2 := x^2
        mpfr_sqr(z2, x0, MPFR_RNDN);
        z2_is_sqr_x = true;

        // z0 := -x^2 / 3
        mpfr_div_ui(z0, z2, 3u, MPFR_RNDN);
        mpfr_neg(z0, z0, MPFR_RNDN);

        // z3 := x^2 / 15
        mpfr_div_ui(z3, z2, 15u, MPFR_RNDN);

        // z0 := -x^2/3 * (1 + x^2/15)
        mpfr_fma(z0, z0, z3, z0, MPFR_RNDN);
    } else {
        //printf("z0: big\n");
        // z3 := tan(x)
        mpfr_tan(z3, x0, MPFR_RNDN);
        z3_is_tan_x = true;

        // z0 := x/tan(x) - 1
        mpfr_div(z0, x0, z3, MPFR_RNDN);
        mpfr_sub_ui(z0, z0, 1u, MPFR_RNDN);
    }

    // rel_err_cancel := 3/2 * 2^(-p) / x^2
    mpfr_div_2ui(rel_err_cancel, rel_err_cancel, 1u, MPFR_RNDN);
    // rel_err_trunc := 2/105 * x^4
    mpfr_mul_ui(rel_err_trunc, rel_err_trunc, 3u, MPFR_RNDU);

    // z1 := d/dx (x/tan(x) - 1)
    if (mpfr_lessequal_p(rel_err_trunc, rel_err_cancel)) {
        //printf("z1: small\n");
        assert(z2_is_sqr_x);
        assert(!z3_is_tan_x);

        //if (!z2_is_sqr_x) {
        //    mpfr_sqr(z2, x0, MPFR_RNDN);
        //    z2_is_sqr_x = true;
        //} // redundant

        // z1 := -2/3 * x
        mpfr_mul_2ui(z1, x0, 1u, MPFR_RNDN);
        mpfr_div_ui(z1, z1, 3u, MPFR_RNDN);
        mpfr_neg(z1, z1, MPFR_RNDN);

        // z3 := 2/15 * x^2
        mpfr_mul_2ui(z3, z2, 1u, MPFR_RNDN);
        //z3_is_tan_x = false; // redundant
        mpfr_div_ui(z3, z3, 15u, MPFR_RNDN);

        // z1 := -2/3*x * (1 + 2/15*x^2)
        mpfr_fma(z1, z1, z3, z1, MPFR_RNDN);
    } else {
        //printf("z1: big\n");
        // z3 := tan(x)
        if (!z3_is_tan_x) {
            mpfr_tan(z3, x0, MPFR_RNDN);
            z3_is_tan_x = true;
        }

        // z1 := -x - z0 / tan(x)
        mpfr_div(z1, z0, z3, MPFR_RNDN);
        mpfr_add(z1, z1, x0, MPFR_RNDN);
        mpfr_neg(z1, z1, MPFR_RNDN);
    }

    // rel_err_cancel := 3/2 * 2^(-p) / x^2
    // rel_err_trunc := 2/21 * x^4
    mpfr_mul_ui(rel_err_trunc, rel_err_trunc, 5u, MPFR_RNDU);

    // z3 := d^2/dx^2 (x/tan(x) - 1)
    if (mpfr_lessequal_p(rel_err_trunc, rel_err_cancel)) {
        //printf("z3: small\n");
        assert(z2_is_sqr_x);
        assert(!z3_is_tan_x);

        //if (!z2_is_sqr_x) {
        //    mpfr_sqr(z2, x0, MPFR_RNDN);
        //    z2_is_sqr_x = true;
        //} // redundant

        // z2 := 2/5 * x^2
        mpfr_mul_2ui(z2, z2, 1u, MPFR_RNDN);
        mpfr_div_ui(z2, z2, 5u, MPFR_RNDN);

        // z3 := -2/3
        mpfr_set_ui(z3, 2u, MPFR_RNDN);
        mpfr_div_ui(z3, z3, 3u, MPFR_RNDN);
        mpfr_neg(z3, z3, MPFR_RNDN);

        // z3 := -2/3 * (1 + 2/5*x^2)
        mpfr_fma(z3, z3, z2, z3, MPFR_RNDN);
    } else {
        //printf("z3: big\n");
        // z3 := tan(x)
        if (!z3_is_tan_x) {
            mpfr_tan(z3, x0, MPFR_RNDN);
            z3_is_tan_x = true;
        }

        // z3 := -2 * (1 + z1 / tan(x))
        mpfr_div(z3, z1, z3, MPFR_RNDN);
        mpfr_add_ui(z3, z3, 1u, MPFR_RNDN);
        mpfr_mul_2ui(z3, z3, 1u, MPFR_RNDN);
        mpfr_neg(z3, z3, MPFR_RNDN);
    }

    mpfr_mul(z2, x1, x2, MPFR_RNDN);
    mpfr_fmma(z3, z3, z2, z1, x3, MPFR_RNDN);
    mpfr_mul(z2, z1, x2, MPFR_RNDN);
    mpfr_mul(z1, z1, x1, MPFR_RNDN);

    // We actually have error bounds here so we could apply Ziv's strategy
    // to guarantee correct rounding.
    // What we have computed _should_ already be a faithful rounding. (Proof?)

    mpfr_set(z->_0, z0, MPFR_RNDN);
    mpfr_set(z->_1, z1, MPFR_RNDN);
    mpfr_set(z->_2, z2, MPFR_RNDN);
    mpfr_set(z->_3, z3, MPFR_RNDN);

    tmp_pop(tmp, z3);
    tmp_pop(tmp, z2);
    tmp_pop(tmp, z1);
    tmp_pop(tmp, z0);
}
