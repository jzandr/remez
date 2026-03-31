#ifndef IMPL_H
#define IMPL_H

#include <assert.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#include "remez.h"

// Attributes

#define ATTR_HOT __attribute__((hot))
#define ATTR_COLD __attribute__((cold))

// Brach prediction hints

#define LIKELY(x) __builtin_expect(!!(x), 1)
#define UNLIKELY(x) __builtin_expect(!!(x), 0)

#endif /* IMPL_H */
