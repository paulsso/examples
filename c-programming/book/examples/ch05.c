/* ============================================================================
 * ch05.c - worked examples for Chapter 5 of the book: Pointers.
 *
 * Every ```text block in book/05-pointers.md is printed by this program, and
 * every number the chapter states is checked here with CHECK/CHECK_CLOSE.
 * The course's own code is reused by including main.c (its main() renamed).
 *
 * Built by `make book-check CH=5` with -std=c11 -Wall -Wextra -pedantic -O2
 * plus AddressSanitizer and UBSan. No undefined behaviour is executed: the
 * chapter shows UB only in code that is not run. No addresses are printed,
 * only differences of addresses, so the output is deterministic.
 * Platform assumed by the text: x86-64 Linux, GCC, glibc, LP64.
 * ========================================================================== */

#define main course_main
#include "../../main.c"
#undef main

#include <stdint.h>
#include "book_check.h"

/* The static type of an expression, as a string (C11 _Generic). */
#define PTYPE(x) _Generic((x),                                  \
    int *: "int *", const int *: "const int *",                 \
    int (*)[3]: "int (*)[3]", int (*)[4]: "int (*)[4]",         \
    int (*)[10]: "int (*)[10]", default: "other")

/* ---- 5.1 helpers --------------------------------------------------------- */

/* The broken swap: it exchanges its own copies and nothing else. */
static void swap_by_value(int a, int b)
{
    int tmp = a;
    a = b;
    b = tmp;
    (void)a;
    (void)b;
}

/* Two results through two output parameters. */
static void min_max(const int *arr, size_t len, int *lo, int *hi)
{
    *lo = *hi = arr[0];
    for (size_t i = 1; i < len; i++) {
        if (arr[i] < *lo) *lo = arr[i];
        if (arr[i] > *hi) *hi = arr[i];
    }
}

/* A pointer to the first element equal to key, or NULL if there is none. */
static int *find_first(int *arr, size_t len, int key)
{
    for (size_t i = 0; i < len; i++) {
        if (arr[i] == key) return &arr[i];
    }
    return NULL;
}

/* The caller supplies the storage: no lifetime question can arise. */
static int format_celsius(char *buf, size_t size, double t)
{
    return snprintf(buf, size, "%.1f C", t);
}

/* ---- 5.2 helpers --------------------------------------------------------- */

/* Sum of the half-open range [begin, end). */
static long sum_range(const int *begin, const int *end)
{
    long total = 0;
    for (const int *p = begin; p != end; p++) {
        total += *p;
    }
    return total;
}

/* Reverse [lo, hi] with two pointers that walk towards each other. */
static void reverse_ptr(int *arr, size_t len)
{
    if (len < 2) return;
    int *lo = arr, *hi = arr + len - 1;
    while (lo < hi) {
        swap(lo++, hi--);
    }
}

/* The parameter is written as an array but has pointer type. */
static const char *param_type(int a[10])
{
    return PTYPE(a);
}

/* ---- 5.3 helpers --------------------------------------------------------- */

static void add_twice(int *a, const int *b)
{
    *a += *b;
    *a += *b;
}

static int update_and_read(int *p, int *q)
{
    *q = 1;
    *p = 2;
    return *q;
}

static void axpy(size_t n, double a, const double *restrict x, double *restrict y)
{
    for (size_t i = 0; i < n; i++) {
        y[i] += a * x[i];
    }
}

static double dot(size_t n, const double *restrict x, const double *restrict y)
{
    double s = 0.0;
    for (size_t i = 0; i < n; i++) {
        s += x[i] * y[i];
    }
    return s;
}

/* A byte-by-byte forward copy, as a naive memcpy might do it. */
static void forward_copy(unsigned char *dst, const unsigned char *src, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        dst[i] = src[i];
    }
}

/* ---- 5.4 helpers --------------------------------------------------------- */

typedef int (*BinOp)(int, int);

static int op_max(int a, int b) { return MAX(a, b); }

/* Returns the operation for a symbol, or NULL. */
static BinOp op_for(char symbol)
{
    switch (symbol) {
    case '+': return op_add;
    case '-': return op_sub;
    case '*': return op_mul;
    default:  return NULL;
    }
}

/* The same function declared without the typedef. */
static int (*op_for_raw(char symbol))(int, int)
{
    return op_for(symbol);
}

static void count_negative(int *element, void *context)
{
    if (*element < 0) ++*(size_t *)context;
}

static int compare_strings(const void *a, const void *b)
{
    return strcmp(*(const char *const *)a, *(const char *const *)b);
}

/* ---- Exercise helpers ---------------------------------------------------- */

static void sort3(int *a, int *b, int *c)
{
    if (*a > *b) swap(a, b);
    if (*b > *c) swap(b, c);
    if (*a > *b) swap(a, b);
}

static bool div_mod(int n, int d, int *q, int *r)
{
    if (d == 0 || (n == INT_MIN && d == -1)) return false;
    *q = n / d;
    *r = n % d;
    return true;
}

static void advance_past(const char **s, char c)
{
    const char *hit = strchr(*s, c);
    if (hit != NULL) *s = hit + 1;
}

static ptrdiff_t index_of(const int *arr, size_t len, int key)
{
    for (const int *p = arr; p != arr + len; p++) {
        if (*p == key) return p - arr;
    }
    return -1;
}

static int *find_max_last(int *arr, size_t len)
{
    int *best = &arr[0];
    for (size_t i = 1; i < len; i++) {
        if (arr[i] >= *best) best = &arr[i];
    }
    return best;
}

static bool is_even(int v) { return v % 2 == 0; }

static size_t count_if(const int *begin, const int *end, bool (*pred)(int))
{
    size_t n = 0;
    for (const int *p = begin; p != end; p++) {
        if (pred(*p)) n++;
    }
    return n;
}

static size_t count_char(const char *s, char c)
{
    size_t n = 0;
    while ((s = strchr(s, c)) != NULL) {
        n++;
        s++;
    }
    return n;
}

int main(void)
{
    /* ====================================================================
     * 5.1 Addresses, pointers and indirection
     * ==================================================================== */
    example("5.1", "Objects occupy consecutive bytes");
    {
        int arr[4] = { 10, 20, 30, 40 };
        printf("sizeof: char %zu, int %zu, double %zu, int[4] %zu\n",
               sizeof(char), sizeof(int), sizeof(double), sizeof arr);
        printf("byte offset of &arr[i] from &arr[0]:");
        for (size_t i = 0; i < 4; i++) {
            ptrdiff_t off = (char *)&arr[i] - (char *)&arr[0];
            printf(" %td", off);
            CHECK(off == (ptrdiff_t)(i * sizeof(int)), "offset of arr[%zu]", i);
        }
        printf("\n");
        CHECK(sizeof(char) == 1 && sizeof(int) == 4 && sizeof(double) == 8, "LP64 sizes");
        CHECK(sizeof arr == 16, "int[4] is 16 bytes");
    }

    example("5.2", "Address-of and dereference");
    {
        int value = 10;
        int *ptr = &value;
        printf("value = %d, *ptr = %d, ptr == &value: %s\n",
               value, *ptr, ptr == &value ? "yes" : "no");
        CHECK(*ptr == 10 && ptr == &value, "ptr points at value");
        *ptr = 99;
        printf("after *ptr = 99: value = %d\n", value);
        CHECK(value == 99, "write through the pointer changes value");
        int via = *&value;
        int *again = &*ptr;
        printf("*&value == value: %s, &*ptr == ptr: %s\n",
               via == value ? "yes" : "no", again == ptr ? "yes" : "no");
        CHECK(via == value && again == ptr, "& and * are inverses");
    }

    example("5.3", "Every pointer here is 8 bytes");
    {
        printf("sizeof: char* %zu, int* %zu, double* %zu, Student* %zu, void* %zu, int(*)(int,int) %zu\n",
               sizeof(char *), sizeof(int *), sizeof(double *), sizeof(Student *),
               sizeof(void *), sizeof(int (*)(int, int)));
        printf("sizeof(Student) = %zu, but a pointer to one is still %zu\n",
               sizeof(Student), sizeof(Student *));
        CHECK(sizeof(char *) == 8 && sizeof(int *) == 8 && sizeof(double *) == 8 &&
              sizeof(Student *) == 8 && sizeof(void *) == 8 && sizeof(int (*)(int, int)) == 8,
              "LP64 pointers are 64 bits");
        CHECK(sizeof(Student) == 48, "Student is 48 bytes");
    }

    example("5.4", "swap by value and by address");
    {
        int x = 1, y = 2;
        swap_by_value(x, y);
        printf("swap_by_value(x, y): x = %d, y = %d\n", x, y);
        CHECK(x == 1 && y == 2, "by-value swap changes nothing");
        swap(&x, &y);
        printf("swap(&x, &y):        x = %d, y = %d\n", x, y);
        CHECK(x == 2 && y == 1, "course swap exchanges");
    }

    example("5.5", "Output parameters");
    {
        int q = -1;
        bool ok1 = safe_divide(17, 5, &q);
        printf("safe_divide(17, 5, &q)       -> %s, q = %d\n", ok1 ? "true" : "false", q);
        CHECK(ok1 && q == 3, "17 / 5 = 3");
        q = -1;
        bool ok2 = safe_divide(1, 0, &q);
        printf("safe_divide(1, 0, &q)        -> %s, q = %d (untouched)\n", ok2 ? "true" : "false", q);
        CHECK(!ok2 && q == -1, "division by zero refused");
        bool ok3 = safe_divide(INT_MIN, -1, &q);
        printf("safe_divide(INT_MIN, -1, &q) -> %s\n", ok3 ? "true" : "false");
        CHECK(!ok3, "INT_MIN / -1 refused");
        int data[] = { 7, -3, 12, 0, 5 };
        int lo, hi;
        min_max(data, ARRAY_LEN(data), &lo, &hi);
        printf("min_max({7, -3, 12, 0, 5}) -> lo = %d, hi = %d\n", lo, hi);
        CHECK(lo == array_min(data, ARRAY_LEN(data)) && hi == array_max(data, ARRAY_LEN(data)),
              "min_max agrees with array_min/array_max");
        CHECK(lo == -3 && hi == 12, "lo -3 hi 12");
    }

    example("5.6", "NULL as a search result");
    {
        int arr[] = { 10, 20, 30, 40 };
        int *hit = find_first(arr, ARRAY_LEN(arr), 30);
        int *miss = find_first(arr, ARRAY_LEN(arr), 99);
        if (hit != NULL) printf("find_first(30): found at index %td\n", hit - arr);
        if (miss == NULL) printf("find_first(99): NULL, not found\n");
        CHECK(hit == &arr[2] && miss == NULL, "find_first hit and miss");
        printf("!miss = %d, (miss == 0) = %d, hit ? 1 : 0 = %d\n", !miss, miss == 0, hit ? 1 : 0);
        CHECK((!miss) == 1 && (miss == 0) == 1, "null pointer is false");
    }

    example("5.7", "Storage that outlives the call");
    {
        const char *day = weekday_name(3);
        printf("weekday_name(3) -> \"%s\" (a string literal: static storage)\n", day);
        CHECK(strcmp(day, "Wednesday") == 0, "weekday 3");
        char buf[16];
        int n = format_celsius(buf, sizeof buf, 21.5);
        printf("format_celsius(buf, %zu, 21.5) -> \"%s\" (%d chars, caller's buffer)\n",
               sizeof buf, buf, n);
        CHECK(strcmp(buf, "21.5 C") == 0 && n == 6, "caller-supplied buffer");
        char tiny[16];
        volatile size_t tiny_size = 4;   /* a 4-byte limit, hidden from -Wformat-truncation */
        int need = format_celsius(tiny, tiny_size, 21.5);
        printf("format_celsius(tiny, %zu, 21.5) -> \"%s\" (needed %d chars, truncated)\n",
               (size_t)tiny_size, tiny, need);
        CHECK(strcmp(tiny, "21.") == 0 && need == 6, "snprintf truncates safely");
    }

    example("5.8", "Pointers to pointers");
    {
        int value = 99, other = 7;
        int *ptr = &value;
        int **pp = &ptr;
        printf("**pp = %d\n", **pp);
        CHECK(**pp == 99, "**pp");
        *pp = &other;
        printf("after *pp = &other: *ptr = %d\n", *ptr);
        CHECK(ptr == &other && *ptr == 7, "redirected through pp");
        const char *text = "12 345 6";
        const char *s = text;
        char *end;
        long got[3];
        int count = 0;
        for (;;) {
            long v = strtol(s, &end, 10);
            if (end == s) break;
            got[count++] = v;
            s = end;
        }
        printf("strtol over \"%s\": %ld, %ld, %ld; stopped at offset %td\n",
               text, got[0], got[1], got[2], s - text);
        CHECK(count == 3 && got[0] == 12 && got[1] == 345 && got[2] == 6, "three numbers");
        CHECK(s - text == (ptrdiff_t)strlen(text), "stopped at the end");
    }

    /* ====================================================================
     * 5.2 Pointer arithmetic and arrays
     * ==================================================================== */
    example("5.9", "p + 1 advances by sizeof *p");
    {
        char ca[2];
        int ia[2];
        double da[2];
        Student sa[2];
        ptrdiff_t dc = (char *)(ca + 1) - (char *)ca;
        ptrdiff_t di = (char *)(ia + 1) - (char *)ia;
        ptrdiff_t dd = (char *)(da + 1) - (char *)da;
        ptrdiff_t ds = (char *)(sa + 1) - (char *)sa;
        printf("p+1 advances: char %td, int %td, double %td, Student %td bytes\n", dc, di, dd, ds);
        CHECK(dc == (ptrdiff_t)sizeof(char) && di == (ptrdiff_t)sizeof(int) &&
              dd == (ptrdiff_t)sizeof(double) && ds == (ptrdiff_t)sizeof(Student),
              "arithmetic scales by sizeof");
        CHECK(ds == 48, "Student stride 48");
        printf("(ia + 1) - ia = %td element, not %td bytes\n", (ia + 1) - ia, di);
        CHECK((ia + 1) - ia == 1, "difference counts elements");
    }

    example("5.10", "Subscripting is pointer arithmetic");
    {
        int arr[] = { 10, 20, 30, 40 };
        int *p = arr;
        printf("pointer walk : ");
        for (size_t i = 0; i < ARRAY_LEN(arr); i++) {
            printf("%d ", *(p + i));
            CHECK(*(p + i) == arr[i] && &arr[i] == arr + i, "a[i] == *(a+i)");
        }
        printf("\n");
        printf("arr[2] = %d, *(arr + 2) = %d, 2[arr] = %d, p[2] = %d\n",
               arr[2], *(arr + 2), 2[arr], p[2]);
        CHECK(arr[2] == 30 && 2[arr] == 30 && p[2] == 30, "all four spellings");
        printf("increment walk: ");
        for (const int *q = arr; q != arr + 4; q++) printf("%d ", *q);
        printf("\n");
    }

    example("5.11", "find_max_ptr and pointer subtraction");
    {
        int arr[] = { 10, 20, 30, 40 };
        int *max = find_max_ptr(arr, ARRAY_LEN(arr));
        printf("max element is %d at index %td\n", *max, max - arr);
        CHECK(*max == 40 && max - arr == 3, "max 40 at 3");
        *max = 0;
        printf("after zeroing max: ");
        print_int_array(arr, ARRAY_LEN(arr));
        printf("\n");
        CHECK(arr[3] == 0, "zeroed through pointer");
        int ties[] = { 5, 9, 2, 9 };
        int *t = find_max_ptr(ties, ARRAY_LEN(ties));
        printf("ties {5, 9, 2, 9}: find_max_ptr returns index %td (first occurrence)\n", t - ties);
        CHECK(t - ties == 1, "ties -> first occurrence");
        printf("sizeof(ptrdiff_t) = %zu, PTRDIFF_MAX = %td\n", sizeof(ptrdiff_t), (ptrdiff_t)PTRDIFF_MAX);
        CHECK(sizeof(ptrdiff_t) == 8 && PTRDIFF_MAX == INT64_MAX, "ptrdiff_t is 64-bit");
    }

    example("5.12", "Half-open ranges and the one-past-the-end pointer");
    {
        int a[] = { 3, 1, 4, 1, 5, 9, 2, 6 };
        const int *begin = a, *end = a + ARRAY_LEN(a);
        long s = sum_range(begin, end);
        printf("sum over [a, a + 8)      = %ld, end - begin = %td\n", s, end - begin);
        CHECK(s == array_sum(a, ARRAY_LEN(a)) && s == 31, "sum 31");
        printf("sum over [a + 2, a + 5)  = %ld\n", sum_range(a + 2, a + 5));
        CHECK(sum_range(a + 2, a + 5) == 4 + 1 + 5, "middle range 10");
        printf("sum over [a + 8, a + 8)  = %ld (empty range)\n", sum_range(end, end));
        CHECK(sum_range(end, end) == 0, "empty range");
    }

    example("5.13", "Walking backwards without forming a - 1");
    {
        int a[] = { 3, 1, 4, 1, 5, 9, 2, 6 };
        size_t n = ARRAY_LEN(a);
        int out[8];
        size_t k = 0;
        printf("pointer loop : ");
        for (const int *p = a + n; p != a; ) {
            --p;
            printf("%d ", *p);
            out[k++] = *p;
        }
        printf("\n");
        printf("index loop   : ");
        for (size_t i = n; i-- > 0; ) {
            printf("%d ", a[i]);
            CHECK(a[i] == out[n - 1 - i], "same order");
        }
        printf("\n");
        CHECK(k == n && out[0] == 6 && out[7] == 3, "reversed");
    }

    example("5.14", "Relational comparison inside one array");
    {
        int a[] = { 1, 2, 3, 4, 5 };
        reverse_ptr(a, ARRAY_LEN(a));
        printf("reverse_ptr({1, 2, 3, 4, 5}) -> ");
        print_int_array(a, ARRAY_LEN(a));
        printf("\n");
        int b[] = { 1, 2, 3, 4, 5 };
        array_reverse(b, ARRAY_LEN(b));
        CHECK(memcmp(a, b, sizeof a) == 0, "agrees with course array_reverse");
        int u = 0, v = 0;
        printf("&u == &v: %s (equality across objects is defined)\n", &u == &v ? "true" : "false");
        CHECK(&u != &v, "distinct objects compare unequal");
        printf("a < a + 5: %s, a + 5 > a + 2: %s\n", a < a + 5 ? "true" : "false",
               a + 5 > a + 2 ? "true" : "false");
        CHECK(a < a + 5 && a + 5 > a + 2, "relational within one array");
    }

    example("5.15", "Arrays are not pointers");
    {
        int arr[4] = { 1, 2, 3, 4 };
        int *p = arr;
        printf("sizeof arr = %zu, sizeof p = %zu, ARRAY_LEN(arr) = %zu\n",
               sizeof arr, sizeof p, ARRAY_LEN(arr));
        CHECK(sizeof arr == 16 && sizeof p == 8 && ARRAY_LEN(arr) == 4, "sizes");
        ptrdiff_t step_elem = (char *)(arr + 1) - (char *)arr;
        ptrdiff_t step_whole = (char *)(&arr + 1) - (char *)&arr;
        printf("arr + 1 is %td bytes on, &arr + 1 is %td bytes on\n", step_elem, step_whole);
        CHECK(step_elem == 4 && step_whole == 16, "element vs whole-array step");
        printf("type of arr after decay: %s; type of &arr: %s\n", PTYPE(arr), PTYPE(&arr));
        CHECK(strcmp(PTYPE(arr), "int *") == 0 && strcmp(PTYPE(&arr), "int (*)[4]") == 0, "type names");
        CHECK((void *)arr == (void *)&arr, "same address");
    }

    example("5.16", "Array parameters are pointers");
    {
        int arr[10] = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 };
        int m[3][3] = { { 1, 2, 3 }, { 4, 5, 6 }, { 7, 8, 9 } };
        printf("inside param_type(int a[10]), a has type %s\n", param_type(arr));
        CHECK(strcmp(param_type(arr), "int *") == 0, "parameter adjusted to int *");
        printf("int m[3][3] decays to %s; m + 1 is %td bytes on\n", PTYPE(m),
               (char *)(m + 1) - (char *)m);
        CHECK(strcmp(PTYPE(m), "int (*)[3]") == 0 && (char *)(m + 1) - (char *)m == 12,
              "2-D decay once");
        printf("array_sum(arr, ARRAY_LEN(arr)) = %ld\n", array_sum(arr, ARRAY_LEN(arr)));
        CHECK(array_sum(arr, ARRAY_LEN(arr)) == 55, "sum 1..10");
    }

    /* ====================================================================
     * 5.3 Provenance, aliasing, restrict, const
     * ==================================================================== */
    struct Pair { int x[4]; int y[4]; };

    example("5.17", "Same address, different provenance");
    {
        struct Pair pair = { { 0, 0, 0, 0 }, { 0, 0, 0, 0 } };
        int *past_x = pair.x + 4;   /* legal to form and compare, not to dereference */
        printf("pair.x + 4 == pair.y ? %s (same bits, different provenance)\n",
               (void *)past_x == (void *)pair.y ? "yes" : "no");
        CHECK((void *)past_x == (void *)pair.y, "adjacent on this platform");
        printf("past_x - pair.x = %td; offsetof(struct Pair, y) = %zu\n",
               past_x - pair.x, offsetof(struct Pair, y));
        CHECK(past_x - pair.x == 4, "one-past-the-end is a valid pointer value for arithmetic");
        CHECK(offsetof(struct Pair, y) == 16, "no padding between x and y");
    }

    example("5.18", "Reaching y through the whole object");
    {
        struct Pair pair = { { 1, 2, 3, 4 }, { 5, 6, 7, 8 } };
        unsigned char *base = (unsigned char *)&pair;
        int *py = (int *)(base + offsetof(struct Pair, y));
        *py = 50;
        printf("via (char *)&pair + offsetof(y): pair.y[0] = %d\n", pair.y[0]);
        CHECK(pair.y[0] == 50 && py == &pair.y[0], "well-defined route to y");
        int y0;
        memcpy(&y0, base + 4 * sizeof(int), sizeof y0);
        printf("memcpy from byte 16 of pair reads %d\n", y0);
        CHECK(y0 == 50, "byte view of whole object");
    }

    example("5.19", "Round trip through uintptr_t");
    {
        double d[2] = { 1.0, 2.0 };
        void *vp = &d[1];
        uintptr_t bits = (uintptr_t)vp;
        double *back = (double *)(void *)bits;
        printf("(double *)(void *)(uintptr_t)p == p: %s, *back = %.1f\n",
               back == &d[1] ? "yes" : "no", *back);
        CHECK(back == &d[1] && *back == 2.0, "round trip");
        uintptr_t b0 = (uintptr_t)(void *)&d[0];
        printf("address mod _Alignof(double) = %u; integer distance d[1]-d[0] = %u\n",
               (unsigned)(b0 % _Alignof(double)), (unsigned)(bits - b0));
        CHECK(b0 % _Alignof(double) == 0 && bits - b0 == 8, "aligned, 8 apart");
    }

    example("5.20", "Aliasing changes the answer");
    {
        int x = 1, y = 1;
        add_twice(&x, &y);
        printf("add_twice(&x, &y) with x = y = 1: x = %d\n", x);
        CHECK(x == 3, "no alias: 3");
        x = 1;
        add_twice(&x, &x);
        printf("add_twice(&x, &x) with x = 1:     x = %d\n", x);
        CHECK(x == 4, "alias: 4");
        int a = 0, b = 0;
        printf("update_and_read(&a, &b) = %d, update_and_read(&a, &a) = %d\n",
               update_and_read(&a, &b), update_and_read(&a, &a));
        CHECK(update_and_read(&a, &b) == 1 && update_and_read(&a, &a) == 2, "1 vs 2");
    }

    example("5.21", "restrict in axpy and dot");
    {
        double x[] = { 1, 2, 3, 4 };
        double y[] = { 10, 20, 30, 40 };
        axpy(4, 2.0, x, y);
        printf("axpy(4, 2.0, x, y): y = {%.0f, %.0f, %.0f, %.0f}\n", y[0], y[1], y[2], y[3]);
        CHECK(y[0] == 12 && y[1] == 24 && y[2] == 36 && y[3] == 48, "axpy result");
        double xx = dot(4, x, x);
        printf("dot(4, x, x) = %.0f (both restrict, read-only: allowed)\n", xx);
        CHECK(xx == 1 + 4 + 9 + 16, "dot 30");
    }

    example("5.22", "memmove versus a forward copy on overlap");
    {
        char a[] = "123456789";
        char b[] = "123456789";
        memmove(a + 2, a, 5);
        forward_copy((unsigned char *)b + 2, (unsigned char *)b, 5);
        printf("memmove(buf + 2, buf, 5)      -> %s\n", a);
        printf("forward_copy(buf + 2, buf, 5) -> %s\n", b);
        CHECK(strcmp(a, "121234589") == 0, "memmove result");
        CHECK(strcmp(b, "121212189") == 0, "forward copy smears");
        char c[] = "123456789";
        memmove(c, c + 2, 5);
        printf("memmove(buf, buf + 2, 5)      -> %s\n", c);
        CHECK(strcmp(c, "345676789") == 0, "memmove leftwards");
    }

    example("5.23", "Where const goes");
    {
        int a = 1, b = 2;
        const int *p = &a;     /* pointer to const int */
        p = &b;                /* fine: the pointer itself may change */
        int *const q = &a;     /* const pointer to int */
        *q = 5;                /* fine: the int may change */
        printf("const int *p = &b: *p = %d; int *const q = &a after *q = 5: a = %d\n", *p, a);
        CHECK(*p == 2 && a == 5, "const placement");
        printf("type of p: %s, type of q: %s\n", PTYPE(p), PTYPE(q));
        CHECK(strcmp(PTYPE(p), "const int *") == 0 && strcmp(PTYPE(q), "int *") == 0,
              "top-level const dropped in _Generic");
    }

    example("5.24", "const-correct interfaces");
    {
        const char *msg = "hello, world";
        char *comma = strchr(msg, ',');
        printf("strchr(\"%s\", ',') at offset %td; my_strlen = %zu\n", msg, comma - msg, my_strlen(msg));
        CHECK(comma - msg == 5 && my_strlen(msg) == 12, "strchr offset");
        char s[] = "hello";
        s[0] = 'j';
        printf("char s[] = \"hello\"; s[0] = 'j' -> \"%s\" (an array copy may be modified)\n", s);
        CHECK(strcmp(s, "jello") == 0, "jello");
        int data[] = { 2, 4, 6 };
        const int *view = data;
        printf("array_sum(view, 3) = %ld through a const int * view\n", array_sum(view, 3));
        CHECK(array_sum(view, 3) == 12, "sum 12");
    }

    /* ====================================================================
     * 5.4 Function pointers
     * ==================================================================== */
    example("5.25", "apply_operation");
    {
        int r1 = apply_operation(6, 7, op_add);
        int r2 = apply_operation(6, 7, op_sub);
        int r3 = apply_operation(6, 7, op_mul);
        printf("apply_operation(6, 7, op_add) = %d\n", r1);
        printf("apply_operation(6, 7, op_sub) = %d\n", r2);
        printf("apply_operation(6, 7, op_mul) = %d\n", r3);
        CHECK(r1 == 13 && r2 == -1 && r3 == 42, "dispatch");
        int (*fp)(int, int) = op_mul;
        int (*fq)(int, int) = &op_mul;
        printf("fp == fq: %s; fp(6, 7) = %d, (*fp)(6, 7) = %d, (**fp)(6, 7) = %d\n",
               fp == fq ? "yes" : "no", fp(6, 7), (*fp)(6, 7), (**fp)(6, 7));
        CHECK(fp == fq && fp(6, 7) == 42 && (*fp)(6, 7) == 42 && (**fp)(6, 7) == 42, "call spellings");
    }

    example("5.26", "A function that returns a function");
    {
        const char *exprs[] = { "8+5", "8-5", "8*5", "8/5" };
        for (size_t i = 0; i < ARRAY_LEN(exprs); i++) {
            const char *e = exprs[i];
            BinOp op = op_for(e[1]);
            if (op == NULL) {
                printf("%s -> no operation for '%c'\n", e, e[1]);
                CHECK(e[1] == '/', "only / unknown");
                continue;
            }
            int r = op(e[0] - '0', e[2] - '0');
            printf("%s -> %d\n", e, r);
        }
        CHECK(op_for('+')(8, 5) == 13 && op_for('-')(8, 5) == 3 && op_for('*')(8, 5) == 40, "results");
        CHECK(op_for_raw('*') == op_mul, "typedef-free declaration returns the same pointer");
    }

    example("5.27", "qsort and its comparator");
    {
        int a[] = { 5, -2, 9, INT_MIN, 0, INT_MAX };
        qsort(a, ARRAY_LEN(a), sizeof a[0], compare_ints_asc);
        printf("ascending : ");
        for (size_t i = 0; i < ARRAY_LEN(a); i++) printf("%d ", a[i]);
        printf("\n");
        for (size_t i = 1; i < ARRAY_LEN(a); i++) CHECK(a[i - 1] <= a[i], "sorted asc");
        CHECK(a[0] == INT_MIN && a[5] == INT_MAX, "extremes");
        qsort(a, ARRAY_LEN(a), sizeof a[0], compare_ints_desc);
        printf("descending: ");
        for (size_t i = 0; i < ARRAY_LEN(a); i++) printf("%d ", a[i]);
        printf("\n");
        for (size_t i = 1; i < ARRAY_LEN(a); i++) CHECK(a[i - 1] >= a[i], "sorted desc");
        long long diff = (long long)5 - (long long)INT_MIN;
        printf("5 - INT_MIN = %lld exceeds INT_MAX = %d: x - y would overflow\n", diff, INT_MAX);
        CHECK(diff == 2147483653LL && diff > INT_MAX, "overflow of naive comparator");
    }

    example("5.28", "A dispatch table");
    {
        struct {
            const char *name;
            int (*fn)(int, int);
        } ops[] = {
            { "add", op_add },
            { "sub", op_sub },
            { "mul", op_mul },
        };
        const int direct[] = { op_add(9, 4), op_sub(9, 4), op_mul(9, 4) };
        for (size_t i = 0; i < ARRAY_LEN(ops); i++) {
            int r = ops[i].fn(9, 4);
            printf("table dispatch %s(9, 4) = %d\n", ops[i].name, r);
            CHECK(r == direct[i], "entry %zu matches direct call", i);
        }
        CHECK(direct[0] == 13 && direct[1] == 5 && direct[2] == 36, "13 5 36");
        printf("sizeof ops = %zu bytes for %zu entries\n", sizeof ops, ARRAY_LEN(ops));
        CHECK(sizeof ops == 48, "3 entries of 16 bytes");
    }

    example("5.29", "Callbacks with a context pointer");
    {
        int data[] = { 1, 2, 3, 4 };
        int factor = 3;
        for_each_int(data, ARRAY_LEN(data), scale_element, &factor);
        printf("for_each_int(scale_element, &factor = 3) -> ");
        print_int_array(data, ARRAY_LEN(data));
        printf("\n");
        CHECK(data[0] == 3 && data[3] == 12, "scaled");
        long total = 0;
        for_each_int(data, ARRAY_LEN(data), accumulate_element, &total);
        printf("for_each_int(accumulate_element, &total) -> total = %ld\n", total);
        CHECK(total == 30, "total 30");
    }

    example("5.30", "Converting between function pointer types");
    {
        typedef void (*AnyFn)(void);
        AnyFn stored = (AnyFn)op_mul;            /* §6.3.2.3p8: allowed */
        BinOp back = (BinOp)stored;              /* converted back before the call */
        printf("round trip through void (*)(void): back == op_mul: %s, back(6, 7) = %d\n",
               back == op_mul ? "yes" : "no", back(6, 7));
        CHECK(back == op_mul && back(6, 7) == 42, "fp round trip");
        printf("sizeof(void (*)(void)) = %zu, sizeof(void *) = %zu (equal on this platform only)\n",
               sizeof(AnyFn), sizeof(void *));
        CHECK(sizeof(AnyFn) == sizeof(void *), "LP64 equal sizes");
    }

    /* ====================================================================
     * Exercise answers (checked, not quoted in the chapter)
     * ==================================================================== */
    printf("\n--- Exercise answers\n");
    {
        double d[3];
        ptrdiff_t e1 = (char *)&d[2] - (char *)&d[0];
        printf("5.1: %td\n", e1);
        CHECK(e1 == 16, "Ex 5.1");

        int v = 5;
        int *p = &v;
        *p += 1;
        (*p)++;
        printf("5.3: v = %d\n", v);
        CHECK(v == 7, "Ex 5.3");

        printf("5.4: sizeof(int **) = %zu\n", sizeof(int **));
        CHECK(sizeof(int **) == 8, "Ex 5.4");

        int a = 3, b = 1, c = 2;
        sort3(&a, &b, &c);
        printf("5.5: %d %d %d\n", a, b, c);
        CHECK(a == 1 && b == 2 && c == 3, "Ex 5.5");
        int x = 9, y = 9, z = 1;
        sort3(&x, &y, &z);
        CHECK(x == 1 && y == 9 && z == 9, "Ex 5.5 ties");

        int q, r;
        bool ok = div_mod(-7, 2, &q, &r);
        printf("5.7: q = %d, r = %d\n", q, r);
        CHECK(ok && q == -3 && r == -1 && q * 2 + r == -7, "Ex 5.7");
        CHECK(!div_mod(1, 0, &q, &r) && !div_mod(INT_MIN, -1, &q, &r), "Ex 5.7 refusals");

        const char *kv = "key=value";
        advance_past(&kv, '=');
        printf("5.10: %s\n", kv);
        CHECK(strcmp(kv, "value") == 0, "Ex 5.10");

        int a1 = 1, b1 = 2;
        int *pa = &a1;
        int **ppa = &pa;
        *ppa = &b1;
        **ppa = 5;
        printf("5.11: a = %d, b = %d\n", a1, b1);
        CHECK(a1 == 1 && b1 == 5, "Ex 5.11");

        short s8[8];
        long long q8[8];
        ptrdiff_t ds = (char *)(s8 + 3) - (char *)s8, dq = (char *)(q8 + 3) - (char *)q8;
        printf("5.13: %td %td\n", ds, dq);
        CHECK(ds == 6 && dq == 24, "Ex 5.13");

        int arr6[] = { 3, 1, 4, 1, 5, 9 };
        printf("5.15: %td %td\n", index_of(arr6, 6, 9), index_of(arr6, 6, 7));
        CHECK(index_of(arr6, 6, 9) == 5 && index_of(arr6, 6, 7) == -1 && index_of(arr6, 6, 1) == 1,
              "Ex 5.15");

        int ties[] = { 5, 9, 2, 9 };
        printf("5.16: %td\n", find_max_last(ties, 4) - ties);
        CHECK(find_max_last(ties, 4) - ties == 3, "Ex 5.16");

        int pi8[] = { 3, 1, 4, 1, 5, 9, 2, 6 };
        size_t ev = count_if(pi8, pi8 + 8, is_even);
        printf("5.19: %zu\n", ev);
        CHECK(ev == 3, "Ex 5.19");

        char hs[] = "hello";
        const char *ht = "hello";
        printf("5.21: %zu %zu %zu %zu\n", sizeof hs, sizeof ht, strlen(hs), strlen(ht));
        CHECK(sizeof hs == 6 && sizeof ht == 8 && strlen(hs) == 5 && strlen(ht) == 5, "Ex 5.21");

        size_t psz = sizeof(int *), isz = sizeof(int);
        printf("5.22: %zu\n", psz / isz);
        CHECK(psz / isz == 2, "Ex 5.22");

        int m34[3][4];
        ptrdiff_t r1 = (char *)(m34 + 1) - (char *)m34, r2 = (char *)(&m34 + 1) - (char *)&m34;
        printf("5.23: %td %td\n", r1, r2);
        CHECK(r1 == 16 && r2 == 48, "Ex 5.23");
        double g[3][4] = { { 0 } };
        double (*row)[4] = &g[2];
        (*row)[1] = 7.0;
        CHECK(g[2][1] == 7.0 && row == g + 2, "Ex 5.24");

        struct Pair sp;
        printf("5.26: %zu\n", offsetof(struct Pair, y));
        CHECK(offsetof(struct Pair, y) == 16 && sizeof sp == 32, "Ex 5.26");

        int aa = 0, bb = 0;
        printf("5.30: %d %d\n", update_and_read(&aa, &bb), update_and_read(&aa, &aa));
        CHECK(update_and_read(&aa, &bb) == 1 && update_and_read(&aa, &aa) == 2, "Ex 5.30");

        double xs[] = { 1, 2, 3, 4 };
        CHECK(dot(4, xs, xs) == 30.0, "Ex 5.31");

        printf("5.35: %zu\n", count_char("a,b,,c", ','));
        CHECK(count_char("a,b,,c", ',') == 3 && count_char("", ',') == 0, "Ex 5.35");

        double (*fns[3])(double) = { sin, cos, sqrt };
        printf("5.36: %.1f %.1f %.1f\n", fns[0](0.0), fns[1](0.0), fns[2](0.0));
        CHECK(fns[0](0.0) == 0.0 && fns[1](0.0) == 1.0 && fns[2](0.0) == 0.0, "Ex 5.36");
        CHECK_CLOSE(fns[2](2.0), 1.4142135623730951, 1e-15, "Ex 5.36 sqrt 2");

        const char *names[] = { "pear", "apple", "fig" };
        qsort(names, 3, sizeof names[0], compare_strings);
        printf("5.39: %s %s %s\n", names[0], names[1], names[2]);
        CHECK(strcmp(names[0], "apple") == 0 && strcmp(names[1], "fig") == 0 &&
              strcmp(names[2], "pear") == 0, "Ex 5.39");

        printf("5.40: %d\n", op_max(9, 4));
        CHECK(op_max(9, 4) == 9 && op_max(-1, -5) == -1, "Ex 5.40");

        int neg[] = { 3, -1, 4, -1, -5 };
        size_t nneg = 0;
        for_each_int(neg, 5, count_negative, &nneg);
        printf("5.41: %zu\n", nneg);
        CHECK(nneg == 3, "Ex 5.41");
    }

    return book_finish(5);
}
