#include <assert.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

/*
 * Save a matrix or vector of doubles in the .npy format.
 * Reference: https://numpy.org/doc/stable/reference/generated/numpy.lib.format.html
 *
 * Quick Overview of the Format, Version 1.0:
 * - Header (SHOULD be a multiple of 64 bytes) - Here 128 bytes
 *   - Magic (6 bytes)
 *     - Literal "\x93NUMPY"
 *   - Major Version number (1 byte)
 *     - Literal "\x01"
 *   - Minor Version number (1 byte)
 *     - Literal "\x00"
 *   - Remaining header length (2 bytes, little endian unsigned) - Here 128-6-1-1-2 = 118 = 0x0076
 *     - Here Literal "\x76\x00"
 *   - Python literal dictionary, containing the following 3 keys (SHOULD be in alphabetical order):
 *     - 'descr': numpy dtype, examples:
 *       - '<f8': Little endian IEEE 754 binary64 (double)
 *       - '>f8': Big endian IEEE 754 binary64 (double)
 *       - '=f8': Hardware Native (non portable) IEEE 754 binary64 (double)
 *     - 'fortran_order': bool
 *       - True: Column major storage
 *       - False: Row major storage
 *     - 'shape': tuple of int
 *       - Number of elements per axis
 *   - Padding with spaces ' ' for the remaining header length - 1 bytes
 *   - Final newline character '\n' (1 byte)
 * - Contiguous storage of the array elements
 *
 * Can be loaded in python like:
 * >>> import numpy as np
 * >>> A = np.load("A.npy")
 */

#if defined __FLOAT_WORD_ORDER__ && defined __ORDER_LITTLE_ENDIAN__ && defined __ORDER_BIG_ENDIAN__
#  if __FLOAT_WORD_ORDER__ == __ORDER_LITTLE_ENDIAN__
#    define NPY_BYTE_ORDER "<" // Little Endian
#  elif __FLOAT_WORD_ORDER__ == __ORDER_BIG_ENDIAN__
#    define NPY_BYTE_ORDER ">" // Big Endian
#  else
#    error "__FLOAT_WORD_ORDER__ should be __ORDER_LITTLE_ENDIAN__ or __ORDER_BIG_ENDIAN__"
#  endif
#else
#  define NPY_BYTE_ORDER "=" // Hardware native (Non portable)
#endif

#define NPY_HEADER_LENGTH 128 // Should be a multiple of 64

#define NPY_MAGIC "\x93NUMPY\x01\x00\x76\x00"
#define NPY_MAGIC_LENGTH 10

#define NPY_DICT_VEC "{'descr': '" NPY_BYTE_ORDER "f8', 'fortran_order': False, 'shape': (%lu,)}"
#define NPY_DICT_MAT_AS_ROW "{'descr': '" NPY_BYTE_ORDER "f8', 'fortran_order': False, 'shape': (%lu, %lu)}"
#define NPY_DICT_MAT_AS_COL "{'descr': '" NPY_BYTE_ORDER "f8', 'fortran_order': True, 'shape': (%lu, %lu)}"

static_assert(NPY_HEADER_LENGTH > NPY_MAGIC_LENGTH);
static_assert((NPY_HEADER_LENGTH & 63) == 0);

static void npy_header_vec(char header[NPY_HEADER_LENGTH], unsigned long len) {
    char *s = header;
    int n = NPY_HEADER_LENGTH;

    memcpy(s, NPY_MAGIC, NPY_MAGIC_LENGTH);
    s += NPY_MAGIC_LENGTH;
    n -= NPY_MAGIC_LENGTH;
    assert(n > 0);

    int written = snprintf(s, n, NPY_DICT_VEC, len);
    assert(written >= 0);
    assert(written < n);
    s += written;
    n -= written;
    assert(n > 0);

    memset(s, ' ', n-1);
    s[n-1] = '\n';
}

static void npy_header_mat_as_row(char header[NPY_HEADER_LENGTH],
        unsigned long rows, unsigned long cols)
{
    char *s = header;
    int n = NPY_HEADER_LENGTH;

    memcpy(s, NPY_MAGIC, NPY_MAGIC_LENGTH);
    s += NPY_MAGIC_LENGTH;
    n -= NPY_MAGIC_LENGTH;
    assert(n > 0);

    int written = snprintf(s, n, NPY_DICT_MAT_AS_ROW, rows, cols);
    assert(written >= 0);
    assert(written < n);
    s += written;
    n -= written;
    assert(n > 0);

    memset(s, ' ', n-1);
    s[n-1] = '\n';
}

static void npy_header_mat_as_col(char header[NPY_HEADER_LENGTH],
        unsigned long rows, unsigned long cols)
{
    char *s = header;
    int n = NPY_HEADER_LENGTH;

    memcpy(s, NPY_MAGIC, NPY_MAGIC_LENGTH);
    s += NPY_MAGIC_LENGTH;
    n -= NPY_MAGIC_LENGTH;
    assert(n > 0);

    int written = snprintf(s, n, NPY_DICT_MAT_AS_COL, rows, cols);
    assert(written >= 0);
    assert(written < n);
    s += written;
    n -= written;
    assert(n > 0);

    memset(s, ' ', n-1);
    s[n-1] = '\n';
}

static void npy_write(const char *filename, const char *header, const double *a,
        unsigned long len)
{
    FILE *file = fopen(filename, "w");
    assert(file != NULL);

    size_t count = fwrite(header, sizeof *header, NPY_HEADER_LENGTH, file);
    assert(count == NPY_HEADER_LENGTH);

    count = fwrite(a, sizeof *a, len, file);
    assert(count == len);

    int err = fclose(file);
    assert(err == 0);
}

void npy_save_vec(const char *filename, const double *a, unsigned long len) {
    char header[NPY_HEADER_LENGTH];
    npy_header_vec(header, len);
    npy_write(filename, header, a, len);
}

void npy_save_mat_as_row(const char *filename, const double *a,
        unsigned long rows, unsigned long cols)
{
    char header[NPY_HEADER_LENGTH];
    npy_header_mat_as_row(header, rows, cols);
    npy_write(filename, header, a, rows * cols);
}

void npy_save_mat_as_col(const char *filename, const double *a,
        unsigned long rows, unsigned long cols)
{
    char header[NPY_HEADER_LENGTH];
    npy_header_mat_as_col(header, rows, cols);
    npy_write(filename, header, a, rows * cols);
}
