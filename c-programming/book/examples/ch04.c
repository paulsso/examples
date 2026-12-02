/* ============================================================================
 * ch04.c - worked examples for Chapter 4, Matrices and Two-Dimensional Arrays.
 *
 * Every ```text block in book/04-matrices.md is printed by this program, and
 * every number the chapter states is asserted here with CHECK/CHECK_CLOSE.
 * The course's own matrix functions (matrix_print, matrix_add,
 * matrix_multiply, matrix_transpose) are reached by including main.c.
 *
 * Platform of the quoted numbers: x86-64 Linux, GCC, glibc, LP64
 * (int 4 bytes, double 8 bytes, pointers 8 bytes).
 * ========================================================================== */

#define main course_main
#include "../../main.c"
#undef main

#include <complex.h>
#include <stdint.h>

#include "book_check.h"

/* ---------------------------------------------------------------------------
 * Helpers
 * ------------------------------------------------------------------------- */

/* The type of an expression, as a string (C11 _Generic). */
#define TYPE_NAME(x) _Generic((x),                  \
    int *: "int *",                                 \
    int (*)[3]: "int (*)[3]",                       \
    int (*)[3][3]: "int (*)[3][3]",                 \
    default: "other")

/* Print any rows x cols int matrix (a VLA parameter, Section 4.3.1). */
static void print_mat(size_t rows, size_t cols, int m[rows][cols])
{
    for (size_t r = 0; r < rows; r++) {
        printf("   ");
        for (size_t c = 0; c < cols; c++) printf("%4d", m[r][c]);
        printf("\n");
    }
}

static bool mat3_equal(int x[MAT_N][MAT_N], int y[MAT_N][MAT_N])
{
    return memcmp(x, y, sizeof(int[MAT_N][MAT_N])) == 0;
}

/* Deterministic pseudo-random doubles in [-1, 1): a 64-bit LCG. */
static uint64_t lcg_state = 12345u;
static double lcg_unit(void)
{
    lcg_state = lcg_state * 6364136223846793005u + 1442695040888963407u;
    return (double)(lcg_state >> 11) / 9007199254740992.0 * 2.0 - 1.0;
}

/* ---------------------------------------------------------------------------
 * Section 4.1.3: a bounds-checked accessor
 * ------------------------------------------------------------------------- */
static bool mat_get(int m[][MAT_N], size_t rows, size_t r, size_t c, int *out)
{
    if (r >= rows || c >= MAT_N) return false;
    *out = m[r][c];
    return true;
}

/* ---------------------------------------------------------------------------
 * Section 4.2: parameters, a buggy multiply, const
 * ------------------------------------------------------------------------- */
static void show_param(int m[MAT_N][MAT_N])
{
    printf("inside show_param: m has type %s, sizeof *m = %zu\n", TYPE_NAME(m), sizeof *m);
}

/* Bug: b[c][k] instead of b[k][c]. Computes A * B^T. */
static void matrix_multiply_buggy(int a[MAT_N][MAT_N], int b[MAT_N][MAT_N],
                                  int out[MAT_N][MAT_N])
{
    for (int r = 0; r < MAT_N; r++)
        for (int c = 0; c < MAT_N; c++) {
            int dot = 0;
            for (int k = 0; k < MAT_N; k++) dot += a[r][k] * b[c][k];
            out[r][c] = dot;
        }
}

/* Exercise: a[k][r] instead of a[r][k]. Computes A^T * B. */
static void matrix_multiply_buggy2(int a[MAT_N][MAT_N], int b[MAT_N][MAT_N],
                                   int out[MAT_N][MAT_N])
{
    for (int r = 0; r < MAT_N; r++)
        for (int c = 0; c < MAT_N; c++) {
            int dot = 0;
            for (int k = 0; k < MAT_N; k++) dot += a[k][r] * b[k][c];
            out[r][c] = dot;
        }
}

static int matrix_trace(const int m[MAT_N][MAT_N])
{
    int t = 0;
    for (int i = 0; i < MAT_N; i++) t += m[i][i];
    return t;
}

typedef struct {
    int v[MAT_N][MAT_N];
} Mat3;

static int mat3_trace(const Mat3 *m)
{
    int t = 0;
    for (int i = 0; i < MAT_N; i++) t += m->v[i][i];
    return t;
}

static Mat3 mat3_mul(const Mat3 *a, const Mat3 *b)
{
    Mat3 out;
    for (int r = 0; r < MAT_N; r++)
        for (int c = 0; c < MAT_N; c++) {
            int dot = 0;
            for (int k = 0; k < MAT_N; k++) dot += a->v[r][k] * b->v[k][c];
            out.v[r][c] = dot;
        }
    return out;
}

static Mat3 mat3_transpose(const Mat3 *m)
{
    Mat3 out;
    for (int r = 0; r < MAT_N; r++)
        for (int c = 0; c < MAT_N; c++) out.v[c][r] = m->v[r][c];
    return out;
}

/* ---------------------------------------------------------------------------
 * Section 4.3: VLA parameters and heap matrices
 * ------------------------------------------------------------------------- */
static void matmul_rect(size_t n, size_t m, size_t p,
                        int a[n][m], int b[m][p], int out[n][p])
{
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < p; c++) {
            int dot = 0;
            for (size_t k = 0; k < m; k++) dot += a[r][k] * b[k][c];
            out[r][c] = dot;
        }
}

static size_t row_bytes(size_t rows, size_t cols, int a[rows][cols])
{
    (void)rows;
    return sizeof a[0];
}

static void matmul_vla(size_t n, int a[n][n], int b[n][n], int out[n][n])
{
    matmul_rect(n, n, n, a, b, out);
}

/* ---------------------------------------------------------------------------
 * Section 4.4: loop orders, blocking, Pauli matrices
 * ------------------------------------------------------------------------- */
static void mm_ijk(size_t n, double a[n][n], double b[n][n], double c[n][n])
{
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) {
            double sum = 0.0;
            for (size_t k = 0; k < n; k++) sum += a[i][k] * b[k][j];
            c[i][j] = sum;
        }
}

static void mm_ikj(size_t n, double a[n][n], double b[n][n], double c[n][n])
{
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) c[i][j] = 0.0;
    for (size_t i = 0; i < n; i++)
        for (size_t k = 0; k < n; k++) {
            double aik = a[i][k];
            for (size_t j = 0; j < n; j++) c[i][j] += aik * b[k][j];
        }
}

static void mm_ikj_reverse_k(size_t n, double a[n][n], double b[n][n], double c[n][n])
{
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) c[i][j] = 0.0;
    for (size_t i = 0; i < n; i++)
        for (size_t k = n; k-- > 0;) {
            double aik = a[i][k];
            for (size_t j = 0; j < n; j++) c[i][j] += aik * b[k][j];
        }
}

static void mm_blocked(size_t n, size_t bs, double a[n][n], double b[n][n], double c[n][n])
{
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) c[i][j] = 0.0;
    for (size_t ii = 0; ii < n; ii += bs)
        for (size_t kk = 0; kk < n; kk += bs)
            for (size_t jj = 0; jj < n; jj += bs)
                for (size_t i = ii; i < ii + bs && i < n; i++)
                    for (size_t k = kk; k < kk + bs && k < n; k++) {
                        double aik = a[i][k];
                        for (size_t j = jj; j < jj + bs && j < n; j++) c[i][j] += aik * b[k][j];
                    }
}

/* Count cache-line changes along a sequence of byte offsets. */
static size_t lines_touched(size_t start, size_t stride, size_t count, size_t line)
{
    size_t n = 0, last = SIZE_MAX;
    for (size_t t = 0; t < count; t++) {
        size_t l = (start + t * stride) / line;
        if (l != last) { n++; last = l; }
    }
    return n;
}

static void cmatmul(size_t n, double complex a[n][n], double complex b[n][n],
                    double complex out[n][n])
{
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < n; c++) {
            double complex acc = 0;
            for (size_t k = 0; k < n; k++) acc += a[r][k] * b[k][c];
            out[r][c] = acc;
        }
}

static bool cmat_exact(size_t n, double complex a[n][n], double complex b[n][n])
{
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < n; c++)
            if (creal(a[r][c]) != creal(b[r][c]) || cimag(a[r][c]) != cimag(b[r][c])) return false;
    return true;
}

static double cmat_maxdiff(size_t n, double complex a[n][n], double complex b[n][n])
{
    double d = 0;
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < n; c++)
            if (cabs(a[r][c] - b[r][c]) > d) d = cabs(a[r][c] - b[r][c]);
    return d;
}

/* Format a complex number with small integer parts: 0, 1, -i, 2i, 1+i ... */
static const char *cfmt(double complex z, char *buf, size_t size)
{
    double re = creal(z), im = cimag(z);
    if (re == 0) re = 0;   /* print -0 as 0 */
    if (im == 0) im = 0;
    if (im == 0) snprintf(buf, size, "%g", re);
    else if (re == 0) {
        if (im == 1) snprintf(buf, size, "i");
        else if (im == -1) snprintf(buf, size, "-i");
        else snprintf(buf, size, "%gi", im);
    } else snprintf(buf, size, "%g%+gi", re, im);
    return buf;
}

static void cprint2(const char *name, double complex m[2][2])
{
    char b0[32], b1[32], b2[32], b3[32];
    printf("%-10s = [[%s, %s], [%s, %s]]\n", name, cfmt(m[0][0], b0, sizeof b0),
           cfmt(m[0][1], b1, sizeof b1), cfmt(m[1][0], b2, sizeof b2), cfmt(m[1][1], b3, sizeof b3));
}

static void cscale2(double complex s, double complex in[2][2], double complex out[2][2])
{
    for (int r = 0; r < 2; r++)
        for (int c = 0; c < 2; c++) out[r][c] = s * in[r][c];
}

/* ===========================================================================
 * The examples
 * ========================================================================= */

static int A[MAT_N][MAT_N] = { {1, 2, 3}, {4, 5, 6}, {7, 8, 9} };
static int B[MAT_N][MAT_N] = { {2, 0, 1}, {1, 3, 0}, {0, 1, 4} };
static int ID[MAT_N][MAT_N] = { {1, 0, 0}, {0, 1, 0}, {0, 0, 1} };

static void sub_4_1(void)
{
    /* 4.1 */
    example("4.1", "The shape of a two-dimensional array");
    int t[2][4] = { {1, 2, 3, 4}, {5, 6, 7, 8} };
    printf("int t[2][4]:\n");
    print_mat(2, 4, t);
    printf("sizeof t       = %2zu bytes  (8 ints of %zu bytes)\n", sizeof t, sizeof(int));
    printf("sizeof t[0]    = %2zu bytes  (one row of 4 ints)\n", sizeof t[0]);
    printf("sizeof t[0][0] = %2zu bytes  (one int)\n", sizeof t[0][0]);
    printf("rows = ARRAY_LEN(t) = %zu, cols = ARRAY_LEN(t[0]) = %zu\n", ARRAY_LEN(t), ARRAY_LEN(t[0]));
    CHECK(sizeof t == 32 && sizeof t[0] == 16 && sizeof t[0][0] == 4, "sizes 32/16/4");
    CHECK(ARRAY_LEN(t) == 2 && ARRAY_LEN(t[0]) == 4, "2 rows, 4 cols");
    CHECK(sizeof t == 2 * 4 * sizeof(int), "sizeof t = rows*cols*sizeof(int)");

    /* 4.2 */
    example("4.2", "Initializers: nested, flat, designated, inferred");
    int z[3][4] = { {1}, {2, 3} };
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"   /* brace elision is the point here */
    int f[3][4] = { 1, 2, 3, 4, 5 };
#pragma GCC diagnostic pop
    int d[3][4] = { [2][1] = 7, [0][3] = 9 };
    int u[][3] = { {1, 2, 3}, {4, 5, 6} };
    printf("int z[3][4] = { {1}, {2, 3} };\n");
    print_mat(3, 4, z);
    printf("int f[3][4] = { 1, 2, 3, 4, 5 };\n");
    print_mat(3, 4, f);
    printf("int d[3][4] = { [2][1] = 7, [0][3] = 9 };\n");
    print_mat(3, 4, d);
    printf("int u[][3] = { {1, 2, 3}, {4, 5, 6} };  -> %zu rows\n", ARRAY_LEN(u));
    CHECK(z[0][0] == 1 && z[1][0] == 2 && z[1][1] == 3 && z[0][1] == 0 && z[2][3] == 0, "z");
    CHECK(f[0][3] == 4 && f[1][0] == 5 && f[1][1] == 0 && f[2][0] == 0, "brace elision");
    CHECK(d[2][1] == 7 && d[0][3] == 9 && d[0][0] == 0 && d[1][2] == 0, "designators");
    CHECK(ARRAY_LEN(u) == 2, "rows inferred");
    {
        int sum = 0;
        for (int r = 0; r < 3; r++)
            for (int c = 0; c < 4; c++) sum += z[r][c] + f[r][c] + d[r][c];
        CHECK(sum == 6 + 15 + 16, "everything else is zero");
    }

    /* 4.3 */
    example("4.3", "Byte offsets of the course's matrix a");
    int a[MAT_N][MAT_N] = { {1, 2, 3}, {4, 5, 6}, {7, 8, 9} };
    printf("offset of &a[r][c] from the start of a, in bytes:\n");
    printf("         c=0  c=1  c=2\n");
    bool formula = true;
    for (int r = 0; r < MAT_N; r++) {
        printf("  r=%d", r);
        for (int c = 0; c < MAT_N; c++) {
            ptrdiff_t off = (char *)&a[r][c] - (char *)a;
            printf("%5td", off);
            formula &= off == (ptrdiff_t)((size_t)(r * MAT_N + c) * sizeof(int));
        }
        printf("\n");
    }
    printf("(r*3 + c)*sizeof(int) matches all 9 offsets: %s\n", formula ? "yes" : "no");
    CHECK(formula, "row-major address formula");
    CHECK((char *)&a[2][2] - (char *)a == 32, "last element at 32");
    CHECK((char *)&a[1][0] - (char *)&a[0][2] == (ptrdiff_t)sizeof(int), "row 1 follows row 0 directly");

    /* 4.4 */
    example("4.4", "Strides: a + 1, a[0] + 1 and &a + 1");
    printf("expression  type            step in bytes\n");
    printf("a + 1       %-15s %2td\n", TYPE_NAME(a + 1), (char *)(a + 1) - (char *)a);
    printf("a[0] + 1    %-15s %2td\n", TYPE_NAME(a[0] + 1), (char *)(a[0] + 1) - (char *)a[0]);
    printf("&a + 1      %-15s %2td\n", TYPE_NAME(&a + 1), (char *)(&a + 1) - (char *)&a);
    printf("a, *a, a[0], &a[0][0] all hold the same address: %s\n",
           ((void *)a == (void *)*a && (void *)*a == (void *)&a[0][0] && (void *)&a == (void *)a) ? "yes" : "no");
    printf("*(*(a + 2) + 1) = %d = a[2][1]\n", *(*(a + 2) + 1));
    CHECK((char *)(a + 1) - (char *)a == 12, "a+1 steps a row");
    CHECK((char *)(a[0] + 1) - (char *)a[0] == 4, "a[0]+1 steps an int");
    CHECK((char *)(&a + 1) - (char *)&a == 36, "&a+1 steps the whole matrix");
    CHECK(*(*(a + 2) + 1) == 8 && a[2][1] == 8, "subscript is *(*(a+2)+1)");

    /* 4.5 */
    example("4.5", "Row-major and column-major storage");
    int m23[2][3] = { {1, 2, 3}, {4, 5, 6} };
    int m32t[3][2];
    int colmaj[6];
    for (int r = 0; r < 2; r++)
        for (int c = 0; c < 3; c++) {
            colmaj[r + c * 2] = m23[r][c];
            m32t[c][r] = m23[r][c];
        }
    const int *rowmaj = &m23[0][0];
    int flat_rm[6];
    memcpy(flat_rm, m23, sizeof m23);
    printf("A = [[1 2 3], [4 5 6]]\n");
    printf("row-major (C):          ");
    for (int i = 0; i < 6; i++) printf(" %d", flat_rm[i]);
    printf("\ncolumn-major (Fortran): ");
    for (int i = 0; i < 6; i++) printf(" %d", colmaj[i]);
    printf("\ncolumn-major A has the same bytes as row-major A^T: %s\n",
           memcmp(colmaj, m32t, sizeof colmaj) == 0 ? "yes" : "no");
    (void)rowmaj;
    CHECK(flat_rm[0] == 1 && flat_rm[3] == 4 && flat_rm[5] == 6, "row-major order");
    CHECK(colmaj[1] == 4 && colmaj[2] == 2 && colmaj[5] == 6, "column-major order");
    CHECK(memcmp(colmaj, m32t, sizeof colmaj) == 0, "col-major A == row-major A^T");

    /* 4.6 */
    example("4.6", "Walking the whole matrix, the defined ways");
    int sum_nested = 0, sum_char = 0, sum_flat = 0;
    for (int r = 0; r < MAT_N; r++)
        for (int c = 0; c < MAT_N; c++) sum_nested += a[r][c];
    for (size_t i = 0; i < 9; i++) {
        int v;
        memcpy(&v, (char *)a + i * sizeof(int), sizeof v);
        sum_char += v;
    }
    int flat[9];
    memcpy(flat, a, sizeof a);
    for (size_t i = 0; i < ARRAY_LEN(flat); i++) sum_flat += flat[i];
    printf("nested loops:        sum = %d\n", sum_nested);
    printf("bytes via (char *)a: sum = %d\n", sum_char);
    printf("memcpy to int[9]:    sum = %d, flat[5] = %d = a[1][2]\n", sum_flat, flat[5]);
    printf("a[0] + 3 == a[1] (one past row 0 is row 1's address): %s\n", a[0] + 3 == a[1] ? "yes" : "no");
    CHECK(sum_nested == 45 && sum_char == 45 && sum_flat == 45, "sum 45 three ways");
    CHECK(flat[5] == a[1][2] && flat[5] == 6, "flat[5] == a[1][2]");
    CHECK(a[0] + 3 == a[1], "one-past-the-end of row 0 compares equal to row 1");
    CHECK(9 * 10 / 2 == 45, "Gauss: 1 + ... + 9 = 45");

    /* 4.7 */
    example("4.7", "A bounds-checked accessor");
    size_t probes[][2] = { {1, 2}, {0, 3}, {3, 0}, {2, 2} };
    for (size_t i = 0; i < ARRAY_LEN(probes); i++) {
        int v = 0;
        bool ok = mat_get(a, MAT_N, probes[i][0], probes[i][1], &v);
        if (ok) printf("mat_get(a, 3, %zu, %zu) -> %d\n", probes[i][0], probes[i][1], v);
        else printf("mat_get(a, 3, %zu, %zu) -> rejected (out of range)\n", probes[i][0], probes[i][1]);
    }
    {
        int v = 0;
        CHECK(mat_get(a, 3, 1, 2, &v) && v == 6, "(1,2) -> 6");
        CHECK(!mat_get(a, 3, 0, 3, &v) && !mat_get(a, 3, 3, 0, &v), "(0,3), (3,0) rejected");
        CHECK(mat_get(a, 3, 2, 2, &v) && v == 9, "(2,2) -> 9");
    }
}

static void sub_4_2(void)
{
    int a[MAT_N][MAT_N] = { {1, 2, 3}, {4, 5, 6}, {7, 8, 9} };
    int result[MAT_N][MAT_N];

    /* 4.8 */
    example("4.8", "What a matrix parameter really is");
    show_param(a);
    printf("matrix_print(a):\n");
    matrix_print(a);
    CHECK(sizeof *a == 3 * sizeof(int), "a row is 12 bytes");

    /* 4.9 */
    example("4.9", "matrix_add and matrix_transpose on the course's matrix");
    matrix_add(a, ID, result);
    printf("a + identity:\n");
    matrix_print(result);
    CHECK(result[0][0] == 2 && result[1][1] == 6 && result[2][2] == 10 && result[0][1] == 2, "a + I");
    matrix_transpose(a, result);
    printf("transpose of a:\n");
    matrix_print(result);
    CHECK(result[0][1] == 4 && result[1][0] == 2 && result[2][0] == 3 && result[0][2] == 7, "a^T");

    /* 4.10 */
    example("4.10", "matrix_multiply on a non-symmetric pair");
    int ab[MAT_N][MAT_N];
    matrix_multiply(a, B, ab);
    printf("b:\n");
    matrix_print(B);
    printf("a * b:\n");
    matrix_print(ab);
    int hand[MAT_N][MAT_N] = { {4, 9, 13}, {13, 21, 28}, {22, 33, 43} };
    printf("out[1][2] = 4*1 + 5*0 + 6*4 = %d\n", 4 * 1 + 5 * 0 + 6 * 4);
    CHECK(mat3_equal(ab, hand), "a*b matches the hand computation");
    CHECK(ab[1][2] == 28 && 4 * 1 + 5 * 0 + 6 * 4 == 28, "out[1][2] = 28");

    /* 4.11 */
    example("4.11", "A transposed-index bug that the identity test misses");
    int good_i[MAT_N][MAT_N], bad_i[MAT_N][MAT_N], bad_b[MAT_N][MAT_N];
    matrix_multiply(a, ID, good_i);
    matrix_multiply_buggy(a, ID, bad_i);
    matrix_multiply_buggy(a, B, bad_b);
    int mism_good = 0, mism_bad = 0;
    for (int r = 0; r < MAT_N; r++)
        for (int c = 0; c < MAT_N; c++) {
            mism_good += ab[r][c] != hand[r][c];
            mism_bad += bad_b[r][c] != hand[r][c];
        }
    printf("test a * I == a:     correct %s, buggy %s\n",
           mat3_equal(good_i, a) ? "passes" : "FAILS", mat3_equal(bad_i, a) ? "passes" : "FAILS");
    printf("test a * b == hand:  correct %d mismatches, buggy %d mismatches\n", mism_good, mism_bad);
    printf("buggy a * b (really a * b^T):\n");
    matrix_print(bad_b);
    CHECK(mat3_equal(good_i, a) && mat3_equal(bad_i, a), "both pass the identity test");
    CHECK(mism_good == 0 && mism_bad == 9, "the bug changes all 9 entries");
    {
        int bt[MAT_N][MAT_N], abt[MAT_N][MAT_N];
        matrix_transpose(B, bt);
        matrix_multiply(a, bt, abt);
        CHECK(mat3_equal(abt, bad_b), "buggy computes A B^T");
    }

    /* 4.12 */
    example("4.12", "Algebraic properties as tests");
    int abT[MAT_N][MAT_N], at[MAT_N][MAT_N], bt[MAT_N][MAT_N], btat[MAT_N][MAT_N];
    int att[MAT_N][MAT_N], ai[MAT_N][MAT_N], ia[MAT_N][MAT_N], ba[MAT_N][MAT_N];
    matrix_transpose(ab, abT);
    matrix_transpose(a, at);
    matrix_transpose(B, bt);
    matrix_multiply(bt, at, btat);
    matrix_transpose(at, att);
    matrix_multiply(a, ID, ai);
    matrix_multiply(ID, a, ia);
    matrix_multiply(B, a, ba);
    printf("(ab)^T == b^T a^T : %s\n", mat3_equal(abT, btat) ? "yes" : "no");
    printf("(a^T)^T == a      : %s\n", mat3_equal(att, a) ? "yes" : "no");
    printf("a I == I a == a   : %s\n", mat3_equal(ai, a) && mat3_equal(ia, a) ? "yes" : "no");
    printf("a b == b a        : %s\n", mat3_equal(ab, ba) ? "yes" : "no");
    printf("b * a:\n");
    matrix_print(ba);
    CHECK(mat3_equal(abT, btat), "(AB)^T = B^T A^T");
    CHECK(mat3_equal(att, a), "transpose is an involution");
    CHECK(mat3_equal(ai, a) && mat3_equal(ia, a), "identity");
    CHECK(!mat3_equal(ab, ba), "not commutative");
    {
        int hand_ba[MAT_N][MAT_N] = { {9, 12, 15}, {13, 17, 21}, {32, 37, 42} };
        CHECK(mat3_equal(ba, hand_ba), "b*a by hand");
        int agree = 0;
        for (int r = 0; r < MAT_N; r++)
            for (int c = 0; c < MAT_N; c++) agree += ab[r][c] == ba[r][c];
        CHECK(agree == 1 && ab[1][0] == ba[1][0] && ab[1][0] == 13, "only entry (1,0) agrees");
    }

    /* 4.13 */
    example("4.13", "A const-correct function and the cast it needs");
    int tr = matrix_trace((const int (*)[MAT_N])a);
    printf("matrix_trace((const int (*)[3])a) = %d\n", tr);
    CHECK(tr == 1 + 5 + 9 && tr == 15, "trace 15");

    /* 4.14 */
    example("4.14", "Wrapping the matrix in a struct");
    Mat3 ma, mb;
    memcpy(ma.v, a, sizeof ma.v);
    memcpy(mb.v, B, sizeof mb.v);
    Mat3 copy = ma;            /* arrays cannot be assigned; structs can */
    copy.v[0][0] = 100;
    Mat3 prod = mat3_mul(&ma, &mb);
    printf("sizeof(Mat3) = %zu, sizeof(int[3][3]) = %zu\n", sizeof(Mat3), sizeof(int[3][3]));
    printf("after copy = ma; copy.v[0][0] = 100: ma.v[0][0] = %d, copy.v[0][0] = %d\n",
           ma.v[0][0], copy.v[0][0]);
    printf("mat3_trace(&ma) = %d (no cast needed)\n", mat3_trace(&ma));
    printf("mat3_mul(&ma, &mb) returned by value equals matrix_multiply(a, b): %s\n",
           memcmp(prod.v, ab, sizeof ab) == 0 ? "yes" : "no");
    CHECK(sizeof(Mat3) == 36, "no padding on our platform");
    CHECK(ma.v[0][0] == 1 && copy.v[0][0] == 100, "assignment copies");
    CHECK(mat3_trace(&ma) == 15, "trace via struct");
    CHECK(memcmp(prod.v, ab, sizeof ab) == 0, "struct product");
}

static void sub_4_3(void)
{
    /* 4.15 */
    example("4.15", "A VLA-parameter multiply for any shape");
    int ra[2][3] = { {1, 2, 3}, {4, 5, 6} };
    int rb[3][2] = { {7, 8}, {9, 10}, {11, 12} };
    int rc[2][2];
    matmul_rect(2, 3, 2, ra, rb, rc);
    printf("(2x3) * (3x2) =\n");
    print_mat(2, 2, rc);
    printf("inside the callee, sizeof a[0] = %zu for a 2x3 int matrix\n", row_bytes(2, 3, ra));
    CHECK(rc[0][0] == 58 && rc[0][1] == 64 && rc[1][0] == 139 && rc[1][1] == 154, "58 64 139 154");
    CHECK(1 * 7 + 2 * 9 + 3 * 11 == 58, "58 by hand");
    CHECK(row_bytes(2, 3, ra) == 12, "runtime sizeof of a VLA row");

    /* 4.16 */
    example("4.16", "Asking the implementation about optional features");
    printf("__STDC_VERSION__ = %ldL\n", (long)__STDC_VERSION__);
#ifdef __STDC_NO_VLA__
    printf("__STDC_NO_VLA__ is defined: no variable-length arrays\n");
    bool vla = false;
#else
    printf("__STDC_NO_VLA__ is not defined: variable-length arrays are available\n");
    bool vla = true;
#endif
#ifdef __STDC_NO_COMPLEX__
    printf("__STDC_NO_COMPLEX__ is defined: no <complex.h>\n");
    bool cplx = false;
#else
    printf("__STDC_NO_COMPLEX__ is not defined: <complex.h> is available\n");
    bool cplx = true;
#endif
    CHECK(__STDC_VERSION__ == 201112L, "C11");
    CHECK(vla && cplx, "GCC supports both");

    /* 4.17 */
    example("4.17", "A Hilbert matrix in one heap block");
    size_t n = 5;
    double (*h)[n] = malloc(sizeof(double[n][n]));
    if (h == NULL) {
        CHECK(false, "malloc failed");
        return;
    }
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < n; c++) h[r][c] = 1.0 / (double)(r + c + 1);
    printf("sizeof(double[n][n]) = %zu bytes for n = %zu; row stride = %td bytes\n",
           sizeof(double[n][n]), n, (char *)h[1] - (char *)h[0]);
    for (size_t r = 0; r < n; r++) {
        printf("  ");
        for (size_t c = 0; c < n; c++) printf(" %.4f", h[r][c]);
        printf("\n");
    }
    printf("h[3][4] = %g = 1/8 exactly: %s\n", h[3][4], h[3][4] == 0.125 ? "yes" : "no");
    CHECK(sizeof(double[n][n]) == 200, "200 bytes");
    CHECK((char *)h[1] - (char *)h[0] == 40, "stride 40");
    CHECK(h[3][4] == 0.125, "1/8 is exact");
    CHECK((char *)&h[4][0] - (char *)h == (ptrdiff_t)(4 * n * sizeof(double)), "row 4 at 160 bytes");
    free(h);

    /* 4.18 */
    example("4.18", "How big a VLA the default 8 MiB stack could hold");
    const size_t stack_limit = 8u * 1024 * 1024;
    size_t sizes[] = { 512, 1023, 1024, 2048 };
    printf("stack limit (ulimit -s 8192): %zu bytes\n", stack_limit);
    printf("   n   sizeof(double[n][n])   fits?\n");
    for (size_t i = 0; i < ARRAY_LEN(sizes); i++) {
        size_t m = sizes[i];
        size_t bytes = sizeof(double[m][m]);   /* evaluated at run time, nothing allocated */
        if (bytes < stack_limit)
            printf("%5zu   %20zu   yes, %zu bytes to spare\n", m, bytes, stack_limit - bytes);
        else
            printf("%5zu   %20zu   no\n", m, bytes);
        CHECK(bytes == m * m * 8, "n^2 * 8");
    }
    size_t nmax = 0;
    while ((nmax + 1) * (nmax + 1) * sizeof(double) < stack_limit) nmax++;
    printf("largest n with n*n*8 < 8 MiB: %zu\n", nmax);
    CHECK(nmax == 1023, "1023");
    CHECK(stack_limit - 1023u * 1023u * 8u == 16376u, "16376 bytes spare");
    CHECK(1023u * 1023u * 8u == 8372232u && 1024u * 1024u * 8u == 8388608u, "the byte counts");

    /* 4.19 */
    example("4.19", "A flat array with manual indexing");
    size_t rows = 3, cols = 4;
    int *flat = malloc(rows * cols * sizeof *flat);
    if (flat == NULL) {
        CHECK(false, "malloc failed");
        return;
    }
#define IDX(r, c) ((r) * cols + (c))
    for (size_t r = 0; r < rows; r++)
        for (size_t c = 0; c < cols; c++) flat[IDX(r, c)] = (int)(10 * r + c);
    printf("flat[IDX(r, c)] = 10*r + c for a 3x4 matrix:\n");
    for (size_t r = 0; r < rows; r++) {
        printf("   ");
        for (size_t c = 0; c < cols; c++) printf("%4d", flat[IDX(r, c)]);
        printf("\n");
    }
    int (*view)[cols] = (int (*)[cols])flat;
    printf("flat[IDX(2, 1)] = %d, view[2][1] = %d, same object: %s\n", flat[IDX(2, 1)], view[2][1],
           &flat[IDX(2, 1)] == &view[2][1] ? "yes" : "no");
    CHECK(flat[IDX(2, 1)] == 21 && view[2][1] == 21 && &flat[IDX(2, 1)] == &view[2][1], "21");
    CHECK(IDX(2, 1) == 9, "index 9");
#undef IDX
    free(flat);

    /* 4.20 */
    example("4.20", "Pascal's triangle as a jagged array of row pointers");
    enum { PR = 7 };
    int **tri = malloc(PR * sizeof *tri);
    int mallocs = 0;
    size_t bytes = 0;
    if (tri == NULL) {
        CHECK(false, "malloc failed");
        return;
    }
    mallocs++;
    bytes += PR * sizeof *tri;
    bool ok = true;
    for (int r = 0; r < PR; r++) {
        tri[r] = malloc((size_t)(r + 1) * sizeof **tri);
        if (tri[r] == NULL) {
            ok = false;
            for (int k = 0; k < r; k++) free(tri[k]);
            break;
        }
        mallocs++;
        bytes += (size_t)(r + 1) * sizeof **tri;
        tri[r][0] = tri[r][r] = 1;
        for (int c = 1; c < r; c++) tri[r][c] = tri[r - 1][c - 1] + tri[r - 1][c];
    }
    if (!ok) {
        free(tri);
        CHECK(false, "malloc failed");
        return;
    }
    bool sums = true;
    for (int r = 0; r < PR; r++) {
        int s = 0;
        printf("  row %d:", r);
        for (int c = 0; c <= r; c++) {
            printf(" %d", tri[r][c]);
            s += tri[r][c];
        }
        printf("   (sum %d)\n", s);
        sums &= s == 1 << r;
    }
    printf("malloc calls: %d; bytes: %zu pointers + %zu ints = %zu (a 7x7 int array: %zu)\n",
           mallocs, PR * sizeof *tri, (bytes - PR * sizeof *tri), bytes, sizeof(int[PR][PR]));
    CHECK(sums, "row sums are 2^r");
    CHECK(tri[6][3] == 20 && tri[6][2] == 15 && tri[6][1] == 6, "row 6: 1 6 15 20 15 6 1");
    CHECK(mallocs == 8 && bytes == 56 + 112 && sizeof(int[PR][PR]) == 196, "8 mallocs, 168 bytes vs 196");
    CHECK(PR * (PR + 1) / 2 == 28, "28 ints");
    for (int r = 0; r < PR; r++) free(tri[r]);
    free(tri);
}

static void sub_4_4(void)
{
    /* 4.21 */
    example("4.21", "Cache lines touched by one inner loop, N = 1024 doubles");
    const size_t N = 1024, LINE = 64, D = sizeof(double);
    size_t ijk_a = lines_touched(0, D, N, LINE);        /* A[i][k], k varies */
    size_t ijk_b = lines_touched(0, N * D, N, LINE);    /* B[k][j], k varies */
    size_t ikj_b = lines_touched(0, D, N, LINE);        /* B[k][j], j varies */
    size_t ikj_c = lines_touched(0, D, N, LINE);        /* C[i][j], j varies */
    printf("row of %zu doubles = %zu bytes = %zu lines of %zu bytes; column stride = %zu bytes\n",
           N, N * D, N * D / LINE, LINE, N * D);
    printf("order  inner loop        lines of A  lines of B  lines of C  lines per iteration\n");
    printf("ijk    k: A[i][k] B[k][j] %9zu  %10zu  %10zu  %19.3f\n", ijk_a, ijk_b, (size_t)0,
           (double)(ijk_a + ijk_b) / (double)N);
    printf("ikj    j: B[k][j] C[i][j] %9zu  %10zu  %10zu  %19.3f\n", (size_t)0, ikj_b, ikj_c,
           (double)(ikj_b + ikj_c) / (double)N);
    CHECK(ijk_a == 128 && ijk_b == 1024 && ikj_b == 128 && ikj_c == 128, "128 / 1024 / 128 / 128");
    CHECK(N * D == 8192, "8 KiB stride");
    CHECK_CLOSE((double)(ijk_a + ijk_b) / (double)N, 1.125, 1e-15, "1.125 lines per iteration");
    CHECK_CLOSE((double)(ikj_b + ikj_c) / (double)N, 0.25, 1e-15, "0.25 lines per iteration");

    /* 4.22 */
    example("4.22", "ijk and ikj compute the same doubles");
    enum { NM = 64 };
    double (*ma)[NM] = malloc(sizeof(double[NM][NM]));
    double (*mb)[NM] = malloc(sizeof(double[NM][NM]));
    double (*c1)[NM] = malloc(sizeof(double[NM][NM]));
    double (*c2)[NM] = malloc(sizeof(double[NM][NM]));
    double (*c3)[NM] = malloc(sizeof(double[NM][NM]));
    double (*c4)[NM] = malloc(sizeof(double[NM][NM]));
    if (!ma || !mb || !c1 || !c2 || !c3 || !c4) {
        free(ma); free(mb); free(c1); free(c2); free(c3); free(c4);
        CHECK(false, "malloc failed");
        return;
    }
    lcg_state = 12345u;
    for (size_t r = 0; r < NM; r++)
        for (size_t c = 0; c < NM; c++) ma[r][c] = lcg_unit();
    for (size_t r = 0; r < NM; r++)
        for (size_t c = 0; c < NM; c++) mb[r][c] = lcg_unit();
    mm_ijk(NM, ma, mb, c1);
    mm_ikj(NM, ma, mb, c2);
    double maxd = 0;
    for (size_t r = 0; r < NM; r++)
        for (size_t c = 0; c < NM; c++)
            if (fabs(c1[r][c] - c2[r][c]) > maxd) maxd = fabs(c1[r][c] - c2[r][c]);
    printf("N = %d, entries pseudo-random in [-1, 1), seed 12345\n", NM);
    printf("max |C_ijk - C_ikj| = %g; bitwise identical: %s\n", maxd,
           memcmp(c1, c2, sizeof(double[NM][NM])) == 0 ? "yes" : "no");
    CHECK(memcmp(c1, c2, sizeof(double[NM][NM])) == 0 && maxd == 0, "same order of additions");
    free(ma); free(mb); free(c1); free(c2); free(c3); free(c4);

    /* 4.23 */
    example("4.23", "Blocked multiplication, b = 32");
    {
        enum { NB = 96, BS = 32 };
        double (*xa)[NB] = malloc(sizeof(double[NB][NB]));
        double (*xb)[NB] = malloc(sizeof(double[NB][NB]));
        double (*xc)[NB] = malloc(sizeof(double[NB][NB]));
        double (*xd)[NB] = malloc(sizeof(double[NB][NB]));
        if (!xa || !xb || !xc || !xd) {
            free(xa); free(xb); free(xc); free(xd);
            CHECK(false, "malloc failed");
        } else {
            lcg_state = 777u;
            for (size_t r = 0; r < NB; r++)
                for (size_t c = 0; c < NB; c++) { xa[r][c] = lcg_unit(); xb[r][c] = lcg_unit(); }
            mm_ikj(NB, xa, xb, xc);
            mm_blocked(NB, BS, xa, xb, xd);
            size_t tiles = (NB / BS) * (NB / BS) * (NB / BS);
            printf("N = %d, b = %d: %zu tile products of %dx%d\n", NB, BS, tiles, BS, BS);
            printf("three %dx%d tiles of doubles = %zu bytes (an L1 data cache of 32 KiB holds 32768)\n",
                   BS, BS, 3 * sizeof(double[BS][BS]));
            printf("blocked result bitwise equal to ikj: %s\n",
                   memcmp(xc, xd, sizeof(double[NB][NB])) == 0 ? "yes" : "no");
            CHECK(tiles == 27, "27 tile products");
            CHECK(3 * sizeof(double[BS][BS]) == 24576, "24 KiB");
            CHECK(memcmp(xc, xd, sizeof(double[NB][NB])) == 0, "blocked == ikj");
            /* also with a tile size that does not divide N */
            mm_blocked(NB, 40, xa, xb, xd);
            CHECK(memcmp(xc, xd, sizeof(double[NB][NB])) == 0, "ragged tiles also equal");
        }
        free(xa); free(xb); free(xc); free(xd);
    }

    /* 4.24 */
    example("4.24", "Arithmetic intensity and a roofline estimate");
    {
        const double bw = 20.0, peak = 100.0;   /* GB/s and GFLOP/s of a model machine */
        printf("model machine: memory bandwidth %.0f GB/s, peak %.0f GFLOP/s\n", bw, peak);
        printf("scheme            bytes per 2 flops  flop/byte  attainable GFLOP/s\n");
        struct { const char *name; double bytes_per_2flops; } rows_[] = {
            { "ijk (new line)", 64.0 }, { "ikj (streaming)", 8.0 },
            { "blocked b = 16", 16.0 / 16.0 }, { "blocked b = 32", 16.0 / 32.0 }, { "blocked b = 64", 16.0 / 64.0 },
        };
        double want[] = { 0.625, 5.0, 40.0, 80.0, 100.0 };
        for (size_t i = 0; i < ARRAY_LEN(rows_); i++) {
            double ai = 2.0 / rows_[i].bytes_per_2flops;
            double att = ai * bw < peak ? ai * bw : peak;
            printf("%-16s  %17.3f  %9.3f  %18.3f\n", rows_[i].name, rows_[i].bytes_per_2flops, ai, att);
            CHECK_CLOSE(att, want[i], 1e-12, "roofline");
        }
        /* blocked traffic model: (N/b)^3 tile products, each moving 2 b^2 doubles */
        double Nd = 1024, b = 32;
        double traffic = (Nd / b) * (Nd / b) * (Nd / b) * 2 * b * b * 8;
        CHECK_CLOSE(traffic, 16 * Nd * Nd * Nd / b, 1e-12, "16 N^3 / b bytes");
        CHECK_CLOSE(2 * Nd * Nd * Nd / traffic, b / 8, 1e-12, "intensity b/8");
        CHECK_CLOSE(2 * Nd * Nd * Nd / (8 * Nd * Nd * Nd), 0.25, 1e-15, "unblocked 0.25");
    }

    /* 4.25 */
    example("4.25", "double complex in <complex.h>");
    {
        double complex z = 3.0 + 4.0 * I;
        double parts[2];
        memcpy(parts, &z, sizeof parts);
        char b1[32], b2[32];
        printf("z = 3 + 4i: creal %g, cimag %g, cabs %g, conj(z) = %s\n", creal(z), cimag(z), cabs(z),
               cfmt(conj(z), b1, sizeof b1));
        printf("I * I = %s\n", cfmt(I * I, b2, sizeof b2));
        printf("sizeof(double complex) = %zu = 2 * sizeof(double); stored as {%g, %g}\n",
               sizeof(double complex), parts[0], parts[1]);
        CHECK(creal(z) == 3 && cimag(z) == 4 && cabs(z) == 5, "3, 4, 5");
        CHECK(creal(conj(z)) == 3 && cimag(conj(z)) == -4, "conj");
        CHECK(creal(I * I) == -1 && cimag(I * I) == 0, "I^2 = -1");
        CHECK(sizeof(double complex) == 2 * sizeof(double) && parts[0] == 3 && parts[1] == 4, "layout");
    }

    /* 4.26 */
    example("4.26", "The Pauli algebra, checked exactly");
    {
        double complex sx[2][2] = { {0, 1}, {1, 0} };
        double complex sy[2][2] = { {0, -I}, {I, 0} };
        double complex sz[2][2] = { {1, 0}, {0, -1} };
        double complex id[2][2] = { {1, 0}, {0, 1} };
        double complex xy[2][2], yx[2][2], yz[2][2], zx[2][2], xx[2][2], yy[2][2], zz[2][2];
        double complex comm[2][2], anti[2][2], isz[2][2], isx[2][2], isy[2][2], two_isz[2][2];
        cmatmul(2, sx, sy, xy);
        cmatmul(2, sy, sx, yx);
        cmatmul(2, sy, sz, yz);
        cmatmul(2, sz, sx, zx);
        cmatmul(2, sx, sx, xx);
        cmatmul(2, sy, sy, yy);
        cmatmul(2, sz, sz, zz);
        cscale2(I, sz, isz);
        cscale2(I, sx, isx);
        cscale2(I, sy, isy);
        cscale2(2 * I, sz, two_isz);
        double complex zero[2][2] = { {0, 0}, {0, 0} };
        for (int r = 0; r < 2; r++)
            for (int c = 0; c < 2; c++) {
                comm[r][c] = xy[r][c] - yx[r][c];
                anti[r][c] = xy[r][c] + yx[r][c];
            }
        cprint2("sx sy", xy);
        cprint2("sy sx", yx);
        cprint2("[sx, sy]", comm);
        cprint2("{sx, sy}", anti);
        bool sq = cmat_exact(2, xx, id) && cmat_exact(2, yy, id) && cmat_exact(2, zz, id);
        bool cyc = cmat_exact(2, xy, isz) && cmat_exact(2, yz, isx) && cmat_exact(2, zx, isy);
        printf("sx^2 = sy^2 = sz^2 = 1 exactly: %s\n", sq ? "yes" : "no");
        printf("sx sy = i sz, sy sz = i sx, sz sx = i sy exactly: %s\n", cyc ? "yes" : "no");
        printf("[sx, sy] = 2i sz and {sx, sy} = 0 exactly: %s\n",
               cmat_exact(2, comm, two_isz) && cmat_exact(2, anti, zero) ? "yes" : "no");
        CHECK(sq, "squares are the identity");
        CHECK(cyc, "cyclic products");
        CHECK(cmat_exact(2, comm, two_isz), "commutator");
        CHECK(cmat_exact(2, anti, zero), "anticommutator");
    }
}

/* ---------------------------------------------------------------------------
 * Exercise answers
 * ------------------------------------------------------------------------- */
static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 4.1 */
    double g[4][5];
    CHECK(sizeof g == 160 && sizeof g[0] == 40 && sizeof g[0][0] == 8, "Ex 4.1 sizes");
    CHECK(ARRAY_LEN(g) == 4 && ARRAY_LEN(g[0]) == 5, "Ex 4.1 lengths");
    printf("Ex 4.1: sizeof g = %zu, g[0] = %zu, g[0][0] = %zu\n", sizeof g, sizeof g[0], sizeof g[0][0]);

    /* 4.2 */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"
    int k[2][3] = { 1, 2, 3, 4 };
#pragma GCC diagnostic pop
    CHECK(k[0][2] == 3 && k[1][0] == 4 && k[1][1] == 0 && k[1][2] == 0, "Ex 4.2");
    printf("Ex 4.2: k = {{%d,%d,%d},{%d,%d,%d}}\n", k[0][0], k[0][1], k[0][2], k[1][0], k[1][1], k[1][2]);

    /* 4.4 */
    int w[][4] = { [5][0] = 1 };
    CHECK(ARRAY_LEN(w) == 6 && sizeof w == 96, "Ex 4.4");
    printf("Ex 4.4: %zu rows, %zu bytes\n", ARRAY_LEN(w), sizeof w);

    /* 4.5 */
    int m46[4][6];
    CHECK((char *)&m46[2][5] - (char *)m46 == 68, "Ex 4.5 offset 68");
    printf("Ex 4.5: offset of m[2][5] = %td\n", (char *)&m46[2][5] - (char *)m46);

    /* 4.6 */
    double x[10][10];
    CHECK((char *)(x + 1) - (char *)x == 80 && (char *)(x[0] + 1) - (char *)x[0] == 8 &&
              (char *)(&x + 1) - (char *)&x == 800, "Ex 4.6 80 / 8 / 800");
    printf("Ex 4.6: 80, 8, 800\n");

    /* 4.7 */
    CHECK(3 + 2 * 5 == 13, "Ex 4.7 column-major offset 13");
    {
        double a57[5][7];
        /* byte distance through the whole object, not row-pointer arithmetic */
        CHECK(((char *)&a57[3][2] - (char *)a57) / (ptrdiff_t)sizeof(double) == 23, "Ex 4.7 row-major offset 23");
    }

    /* 4.13 */
    int sq[MAT_N][MAT_N], hand_sq[MAT_N][MAT_N] = { {30, 36, 42}, {66, 81, 96}, {102, 126, 150} };
    matrix_multiply(A, A, sq);
    CHECK(mat3_equal(sq, hand_sq), "Ex 4.13 a^2");
    printf("Ex 4.13: a*a row 0 = %d %d %d\n", sq[0][0], sq[0][1], sq[0][2]);

    /* 4.14: in-place transpose through the course function */
    int t[MAT_N][MAT_N];
    memcpy(t, A, sizeof t);
    matrix_transpose(t, t);
    int hand_t[MAT_N][MAT_N] = { {1, 2, 3}, {2, 5, 6}, {3, 6, 9} };
    CHECK(mat3_equal(t, hand_t), "Ex 4.14 matrix_transpose(a, a)");
    printf("Ex 4.14: matrix_transpose(a, a) gives\n");
    matrix_print(t);

    /* 4.15: matrix_multiply(a, b, a) */
    int al[MAT_N][MAT_N];
    memcpy(al, A, sizeof al);
    matrix_multiply(al, B, al);
    int ab[MAT_N][MAT_N];
    matrix_multiply(A, B, ab);
    CHECK(!mat3_equal(al, ab), "Ex 4.15 aliasing output corrupts the product");
    CHECK(al[0][0] == 4 && al[0][1] == 2 * 0 + 2 * 3 + 3 * 1 && al[0][1] == 9 && al[0][2] == 4 * 1 + 9 * 0 + 3 * 4,
          "Ex 4.15 first row");
    printf("Ex 4.15: matrix_multiply(a, b, a) row 0 = %d %d %d (correct: 4 9 13)\n", al[0][0], al[0][1], al[0][2]);

    /* 4.16 */
    int b2[MAT_N][MAT_N], at[MAT_N][MAT_N];
    matrix_multiply_buggy2(A, ID, b2);
    matrix_transpose(A, at);
    CHECK(mat3_equal(b2, at) && !mat3_equal(b2, A), "Ex 4.16 a[k][r] bug yields a^T on the identity test");

    /* 4.17: single-entry matrix E01 catches A B^T */
    int e01[MAT_N][MAT_N] = { {0, 1, 0}, {0, 0, 0}, {0, 0, 0} };
    int g1[MAT_N][MAT_N], b1[MAT_N][MAT_N];
    matrix_multiply(A, e01, g1);
    matrix_multiply_buggy(A, e01, b1);
    CHECK(g1[0][1] == 1 && g1[1][1] == 4 && g1[2][1] == 7 && g1[0][0] == 0, "Ex 4.17 A E01 = column 0 into column 1");
    CHECK(!mat3_equal(g1, b1), "Ex 4.17 the bug is caught");

    /* 4.21 */
    Mat3 ma;
    memcpy(ma.v, A, sizeof ma.v);
    Mat3 mt = mat3_transpose(&ma);
    CHECK(memcmp(mt.v, at, sizeof at) == 0, "Ex 4.21 struct transpose");

    /* 4.22: VLA multiply vs course */
    int v3[MAT_N][MAT_N];
    matmul_vla(MAT_N, A, B, v3);
    CHECK(mat3_equal(v3, ab), "Ex 4.22 VLA multiply equals matrix_multiply");
    printf("Ex 4.22: matmul_vla(3, a, b, out) == matrix_multiply(a, b, out): %s\n", mat3_equal(v3, ab) ? "yes" : "no");

    /* 4.24 */
    int r7[2][7] = { {0} };
    CHECK(row_bytes(2, 7, r7) == 28, "Ex 4.24 sizeof a[0] = 28");
    CHECK(sizeof(int (*)[7]) == 8, "Ex 4.24 sizeof a (an adjusted pointer) = 8 on LP64");

    /* 4.25 */
    {
        size_t n = 5;
        CHECK(n * sizeof(double) == 40 && sizeof(double[n][n]) == 200, "Ex 4.25 40 vs 200 bytes");
    }

    /* 4.26 */
    size_t nm = 0;
    while ((nm + 1) * (nm + 1) * 8 <= 1048576u) nm++;
    CHECK(nm == 362, "Ex 4.26 362");
    printf("Ex 4.26: largest n with n*n*8 <= 1 MiB: %zu\n", nm);

    /* 4.27 */
    CHECK(1000 + 1 == 1001 && 1000 * sizeof(int *) == 8000, "Ex 4.27 1001 mallocs, 8000 bytes of pointers");

    /* 4.28 */
    {
        int n = 7, r = 6, c = 3;
        CHECK(n * (n + 1) / 2 == 28 && r * (r + 1) / 2 + c == 24, "Ex 4.28 28 elements, index 24");
        /* the packed index is a bijection onto 0..27 */
        bool seen[28] = { false };
        bool bij = true;
        for (int i = 0; i < n; i++)
            for (int j = 0; j <= i; j++) {
                int idx = i * (i + 1) / 2 + j;
                bij &= idx >= 0 && idx < 28 && !seen[idx];
                if (idx >= 0 && idx < 28) seen[idx] = true;
            }
        CHECK(bij, "Ex 4.28 packed index is one-to-one");
    }

    /* 4.30: jki */
    {
        const size_t N = 1024;
        size_t la = lines_touched(0, N * 8, N, 64), lc = lines_touched(0, N * 8, N, 64);
        CHECK(la == 1024 && lc == 1024, "Ex 4.30 jki: 2 lines per iteration");
        printf("Ex 4.30: jki touches %zu + %zu lines per %zu iterations\n", la, lc, N);
    }

    /* 4.31: reversed k order changes rounding */
    {
        enum { NM = 64 };
        double (*ma2)[NM] = malloc(sizeof(double[NM][NM]));
        double (*mb2)[NM] = malloc(sizeof(double[NM][NM]));
        double (*c1)[NM] = malloc(sizeof(double[NM][NM]));
        double (*c2)[NM] = malloc(sizeof(double[NM][NM]));
        if (ma2 && mb2 && c1 && c2) {
            lcg_state = 12345u;
            for (size_t r = 0; r < NM; r++)
                for (size_t c = 0; c < NM; c++) ma2[r][c] = lcg_unit();
            for (size_t r = 0; r < NM; r++)
                for (size_t c = 0; c < NM; c++) mb2[r][c] = lcg_unit();
            mm_ikj(NM, ma2, mb2, c1);
            mm_ikj_reverse_k(NM, ma2, mb2, c2);
            int differ = 0;
            double maxd = 0;
            for (size_t r = 0; r < NM; r++)
                for (size_t c = 0; c < NM; c++) {
                    differ += c1[r][c] != c2[r][c];
                    if (fabs(c1[r][c] - c2[r][c]) > maxd) maxd = fabs(c1[r][c] - c2[r][c]);
                }
            CHECK(differ > 0 && maxd < 1e-13, "Ex 4.31 reversed k: some entries differ in the last bits");
            printf("Ex 4.31: reversed k order: %d of %d entries differ, max difference %.1e\n", differ, NM * NM, maxd);
        } else {
            CHECK(false, "malloc failed");
        }
        free(ma2); free(mb2); free(c1); free(c2);
    }

    /* 4.32 */
    {
        size_t bmax = 0;
        while (3 * (bmax + 1) * (bmax + 1) * 8 <= 49152u) bmax++;
        CHECK(bmax == 45, "Ex 4.32 b <= 45");
        CHECK(3 * 32 * 32 * 8 <= 49152 && 3 * 40 * 40 * 8 <= 49152 && 3 * 48 * 48 * 8 > 49152,
              "Ex 4.32 32 and 40 fit, 48 does not");
    }

    /* 4.33 */
    CHECK_CLOSE(2.0 * 32 * 32 * 32 / (2.0 * 32 * 32 * 4), 8.0, 1e-15, "Ex 4.33 float b=32: 8 flop/byte");

    /* 4.34: sx sy sz = i */
    {
        double complex sx[2][2] = { {0, 1}, {1, 0} };
        double complex sy[2][2] = { {0, -I}, {I, 0} };
        double complex sz[2][2] = { {1, 0}, {0, -1} };
        double complex xy[2][2], xyz[2][2], iid[2][2] = { {I, 0}, {0, I} };
        cmatmul(2, sx, sy, xy);
        cmatmul(2, xy, sz, xyz);
        CHECK(cmat_exact(2, xyz, iid), "Ex 4.34 sx sy sz = i 1");

        /* 4.35: U sx U^dagger = cos t sx + sin t sy */
        double th = 0.3;
        double complex U[2][2] = { {cexp(-I * th / 2), 0}, {0, cexp(I * th / 2)} };
        double complex Ud[2][2] = { {conj(U[0][0]), 0}, {0, conj(U[1][1])} };
        double complex t1[2][2], rot[2][2], want[2][2];
        cmatmul(2, U, sx, t1);
        cmatmul(2, t1, Ud, rot);
        for (int r = 0; r < 2; r++)
            for (int c = 0; c < 2; c++) want[r][c] = cos(th) * sx[r][c] + sin(th) * sy[r][c];
        double d = cmat_maxdiff(2, rot, want);
        CHECK(d < 1e-15, "Ex 4.35 rotation about z, max diff %g", d);
        printf("Ex 4.35: max |U sx U^dag - (cos t sx + sin t sy)| = %.1e at t = 0.3\n", d);
    }
}

int main(void)
{
    sub_4_1();
    sub_4_2();
    sub_4_3();
    sub_4_4();
    exercise_answers();
    return book_finish(4);
}
