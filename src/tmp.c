#include "impl.h"

void tmp_init(tmp_ptr tmp, unsigned long capacity, mpfr_prec_t prec) {
    tmp->stack = malloc(capacity * sizeof (mpfr_t));
    assert(tmp->stack != NULL);
    for (unsigned long i = 0; i < capacity; i++) {
        mpfr_init2(tmp->stack[i], prec);
    }
    tmp->capacity = capacity;
    tmp->index = 0;
}

void tmp_clear(tmp_ptr tmp) {
    assert(tmp->index == 0);
    for (unsigned long i = 0; i < tmp->capacity; ++i) {
        mpfr_clear(tmp->stack[i]);
    }
    free(tmp->stack);
    tmp->stack = NULL;
    tmp->capacity = 0;
}

#undef tmp_push
mpfr_ptr tmp_push(tmp_ptr tmp, mpfr_prec_t prec) {
    assert(tmp->index < tmp->capacity);
    mpfr_ptr x = tmp->stack[tmp->index++];
    mpfr_set_prec(x, prec);
    return x;
}

#undef tmp_pop
void tmp_pop(tmp_ptr tmp, mpfr_ptr x) {
    assert(tmp->index > 0);
    tmp->index--;
    assert(tmp->stack[tmp->index] == x);
}
