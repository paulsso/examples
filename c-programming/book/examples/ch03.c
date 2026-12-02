/* ============================================================================
 * ch03.c - worked examples for Chapter 3 of the book: Arrays and Strings.
 *
 * Every ```text block in book/03-arrays-strings.md is printed by this program,
 * and every number the chapter states is asserted here with CHECK. The course
 * code is included directly (main renamed), so the examples run the real
 * array_sum, array_reverse, my_strlen, my_strcmp, is_palindrome, count_words.
 *
 * Build and run (from c-programming/):  make book-check CH=3
 * Platform for the quoted output: x86-64 Linux, GCC, glibc, LP64.
 * ========================================================================== */

#define main course_main
#include "../../main.c"
#undef main

#include <stdint.h>

#include "book_check.h"

/* The type of an expression, as a string. Only the cases this chapter needs. */
#define ARR_TYPE(x) _Generic((x),              \
    int *: "int *",                            \
    int (*)[10]: "int (*)[10]",                \
    int (*)[3]: "int (*)[3]",                  \
    char *: "char *",                          \
    default: "other")

/* Deterministic PRNG (xorshift64*), seeded, so every run prints the same. */
static uint64_t rng_state = 0x9E3779B97F4A7C15ull;
static uint64_t rng_next(void)
{
    rng_state ^= rng_state >> 12;
    rng_state ^= rng_state << 25;
    rng_state ^= rng_state >> 27;
    return rng_state * 0x2545F4914F6CDD1Dull;
}

static int sign(int x) { return (x > 0) - (x < 0); }

/* ---------------------------------------------------------------------------
 * Helpers written for the book (the course has no such functions).
 * ------------------------------------------------------------------------- */

/* Bounds-checked read: the defined alternative to arr[i] with i unchecked. */
static bool get_checked(const int *arr, size_t len, size_t i, int *out)
{
    if (i >= len) return false;
    *out = arr[i];
    return true;
}

/* The parameter is adjusted to int *, so _Generic sees a pointer. */
static bool param_is_pointer(int arr[10])
{
    return _Generic(arr, int *: true, default: false);
}

/* Sum through a pointer to a whole array: the length lives in the type. */
static long sum6(int (*a)[6])
{
    long s = 0;
    for (size_t i = 0; i < sizeof *a / sizeof (*a)[0]; i++) s += (*a)[i];
    return s;
}

/* array_reverse's loop, with a trace of every swap. */
static size_t traced_reverse(int *arr, size_t len, int print)
{
    size_t swaps = 0;
    if (len < 2) return 0;
    for (size_t i = 0, j = len - 1; i < j; i++, j--) {
        if (print) printf("  swap a[%zu]=%d <-> a[%zu]=%d\n", i, arr[i], j, arr[j]);
        int tmp = arr[i];
        arr[i] = arr[j];
        arr[j] = tmp;
        swaps++;
    }
    return swaps;
}

/* A naive comparison that subtracts plain (signed, on x86) chars. */
static int naive_strcmp(const char *a, const char *b)
{
    while (*a != '\0' && *a == *b) {
        a++;
        b++;
    }
    return *a - *b;
}

/* BSD strlcpy semantics: always terminate when size > 0, return strlen(src). */
static size_t my_strlcpy(char *dst, const char *src, size_t size)
{
    size_t n = my_strlen(src);
    if (size > 0) {
        size_t k = n < size - 1 ? n : size - 1;
        memcpy(dst, src, k);
        dst[k] = '\0';
    }
    return n;
}

/* Copy src to dst and return a pointer to the new terminator (POSIX stpcpy). */
static char *my_stpcpy(char *dst, const char *src)
{
    while ((*dst = *src++) != '\0') dst++;
    return dst;
}

/* strlen that counts every byte it reads, terminator included. */
static size_t g_scanned;
static size_t counting_strlen(const char *s)
{
    size_t n = 0;
    while (s[n] != '\0') n++;
    g_scanned += n + 1;
    return n;
}

/* strcat that counts the bytes read while looking for dst's terminator. */
static char *counting_strcat(char *dst, const char *src)
{
    char *start = dst;
    while (*dst != '\0') {
        dst++;
        g_scanned++;
    }
    g_scanned++;                      /* the terminator itself was read */
    my_strcpy(dst, src);
    return start;
}

/* Append k copies of piece; return bytes scanned (strcat) or 0 (stpcpy). */
static size_t schlemiel(char *buf, const char *piece, size_t k, int use_end)
{
    g_scanned = 0;
    buf[0] = '\0';
    char *end = buf;
    for (size_t i = 0; i < k; i++) {
        if (use_end) end = my_stpcpy(end, piece);
        else counting_strcat(buf, piece);
    }
    return g_scanned;
}

/* Not const and not static: the compiler cannot fold its length, so the
 * truncating calls of Example 3.20 compile without -Wformat-truncation. */
char g_hello[] = "hello, world";

/* A length-prefixed string with a fixed capacity. */
typedef struct {
    size_t len;
    char data[64];
} Str;

static bool str_append(Str *s, const char *bytes, size_t n)
{
    if (n > sizeof s->data - s->len) return false;
    memcpy(s->data + s->len, bytes, n);
    s->len += n;
    return true;
}

/* Independent palindrome oracle: filter, lowercase, compare with reverse. */
static bool palindrome_oracle(const char *s)
{
    char f[256];
    size_t n = 0;
    for (; *s != '\0' && n < sizeof f; s++) {
        unsigned char c = (unsigned char)*s;
        if (isalnum(c)) f[n++] = (char)tolower(c);
    }
    for (size_t i = 0; i < n / 2; i++) {
        if (f[i] != f[n - 1 - i]) return false;
    }
    return true;
}

/* Recursive palindrome on a plain lowercase string (Exercise 3.32). */
/* is_palindrome's loop, counting the iterations in which the `if (j > 0)`
 * guard actually stops a decrement (j == 0 at that point). Text of 3.4.2. */
static int palindrome_guard_hits(const char *s)
{
    size_t i = 0, j = strlen(s);
    int hits = 0;
    if (j == 0) return 0;
    j--;
    while (i < j) {
        while (i < j && !isalnum((unsigned char)s[i])) i++;
        while (i < j && !isalnum((unsigned char)s[j])) j--;
        if (tolower((unsigned char)s[i]) != tolower((unsigned char)s[j])) return hits;
        i++;
        if (j > 0) j--; else hits++;
    }
    return hits;
}

static bool pal_rec(const char *s, size_t i, size_t j)
{
    if (j <= i + 1) return true;
    if (s[i] != s[j - 1]) return false;
    return pal_rec(s, i + 1, j - 1);
}

/* Independent word-count oracle: a non-space byte at the start or after a space. */
static size_t words_oracle(const char *s)
{
    size_t n = 0;
    for (size_t i = 0; s[i] != '\0'; i++) {
        bool here = !isspace((unsigned char)s[i]);
        bool before = i > 0 && !isspace((unsigned char)s[i - 1]);
        if (here && !before) n++;
    }
    return n;
}

/* UTF-8: every byte that is not a continuation byte 10xxxxxx starts a code point. */
static size_t utf8_count(const char *s)
{
    size_t n = 0;
    for (; *s != '\0'; s++) {
        if (((unsigned char)*s & 0xC0u) != 0x80u) n++;
    }
    return n;
}

static void print_bytes(const char *s, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        unsigned char c = (unsigned char)s[i];
        if (c == 0) printf(" \\0");
        else if (isprint(c)) printf(" '%c'", c);
        else printf(" 0x%02X", c);
    }
    printf("\n");
}

static void print_ints(const char *label, const int *a, size_t n)
{
    printf("%s", label);
    print_int_array(a, n);
    printf("\n");
}

/* ===========================================================================
 * 3.1 Arrays
 * ========================================================================= */

static void sub_3_1(void)
{
    /* Example 3.1 ---------------------------------------------------------- */
    example("3.1", "Layout of an int array");
    int a[5] = { 10, 20, 30, 40, 50 };
    printf("sizeof a = %zu, sizeof a[0] = %zu, elements = %zu\n",
           sizeof a, sizeof a[0], ARRAY_LEN(a));
    printf("byte offset of a[i] from a[0]:");
    for (size_t i = 0; i < ARRAY_LEN(a); i++) {
        ptrdiff_t off = (char *)&a[i] - (char *)&a[0];
        printf(" %td", off);
        CHECK(off == (ptrdiff_t)(i * sizeof(int)), "a[%zu] at offset %zu", i, i * sizeof(int));
    }
    printf("\n");
    CHECK(sizeof a == 20 && sizeof a[0] == 4 && ARRAY_LEN(a) == 5, "int[5] is 20 bytes");

    /* Example 3.2 ---------------------------------------------------------- */
    example("3.2", "Partial and designated initializers");
    int p[6] = { 1, 2 };
    int d[6] = { [4] = 7, [1] = 3 };
    int z[4] = { 0 };
    int g[] = { [9] = 1 };
    char w[] = "hi";
    print_ints("p = ", p, 6);
    print_ints("d = ", d, 6);
    print_ints("z = ", z, 4);
    printf("ARRAY_LEN(g) = %zu, sizeof w = %zu\n", ARRAY_LEN(g), sizeof w);
    CHECK(p[0] == 1 && p[1] == 2 && p[2] == 0 && p[5] == 0, "partial init zero-fills");
    CHECK(d[1] == 3 && d[4] == 7 && d[0] == 0 && d[2] == 0 && d[5] == 0, "designated init");
    CHECK(z[0] == 0 && z[3] == 0, "{0} zeroes everything");
    CHECK(ARRAY_LEN(g) == 10 && sizeof w == 3 && w[2] == '\0', "sizes from initializers");

    /* Example 3.3 ---------------------------------------------------------- */
    example("3.3", "A checked accessor and the one-past-the-end pointer");
    int v = -1;
    for (size_t i = 3; i <= 5; i++) {
        bool ok = get_checked(a, ARRAY_LEN(a), i, &v);
        printf("get_checked(a, 5, %zu) -> %s", i, ok ? "true" : "false");
        if (ok) printf(", value %d", v);
        printf("\n");
        CHECK(ok == (i < 5), "index %zu is %s", i, i < 5 ? "valid" : "rejected");
    }
    long total = 0;
    for (const int *q = a; q != a + ARRAY_LEN(a); q++) total += *q;
    printf("sum by pointer loop up to a + 5 = %ld\n", total);
    CHECK(total == 150 && array_sum(a, 5) == 150, "10+20+30+40+50 = 150");

    /* Example 3.4 ---------------------------------------------------------- */
    example("3.4", "The course's demo_arrays");
    demo_arrays();
    int numbers[] = { 8, 3, 5, 1, 9, 2 };
    CHECK(array_sum(numbers, 6) == 8 + 3 + 5 + 1 + 9 + 2, "sum 28");
    CHECK(array_sum(numbers, 6) == 28, "sum is 28");
    CHECK(array_max(numbers, 6) == 9 && array_min(numbers, 6) == 1, "max 9, min 1");
    CHECK_CLOSE(array_average(numbers, 6), 28.0 / 6.0, 1e-15, "average 4.666...");

    /* Example 3.5 ---------------------------------------------------------- */
    example("3.5", "Where the cast goes");
    long s = array_sum(numbers, 6);
    size_t n = 6;
    double right = (double)s / (double)n;
    double wrong = (double)(s / (long)n);
    printf("(double)sum / len   = %f\n", right);
    printf("(double)(sum / len) = %f\n", wrong);
    printf("-7 / 2 = %d, -7 %% 2 = %d\n", -7 / 2, -7 % 2);
    CHECK_CLOSE(right, 4.666666666666667, 1e-15, "true average");
    CHECK(wrong == 4.0, "integer division truncates first");
    CHECK(-7 / 2 == -3 && -7 % 2 == -1, "truncation toward zero (C99 and later)");

    /* Example 3.6 ---------------------------------------------------------- */
    example("3.6", "A wide accumulator");
    int big[4] = { INT_MAX, INT_MAX, INT_MAX, INT_MAX };
    long bs = array_sum(big, 4);
    printf("INT_MAX = %d, LONG_MAX = %ld\n", INT_MAX, LONG_MAX);
    int bits = 0;
    for (long x = bs; x > 0; x >>= 1) bits++;
    printf("array_sum of four INT_MAX = %ld (%d value bits + sign = %d bits)\n", bs, bits, bits + 1);
    CHECK(bs == 4L * 2147483647L && bs == 8589934588L, "4 * INT_MAX in long");
    CHECK(bs > INT_MAX, "the sum does not fit in int");
    CHECK(sizeof(long) == 8, "LP64: long is 64 bits");
    CHECK(bits == 33 && bs >= (1L << 32) && bs < (1L << 33), "8589934588 needs 33 value bits");

    /* Example 3.7 ---------------------------------------------------------- */
    example("3.7", "Tracing the two-pointer reversal");
    int t6[] = { 8, 3, 5, 1, 9, 2 };
    size_t sw6 = traced_reverse(t6, 6, 1);
    print_ints("result: ", t6, 6);
    int t7[] = { 1, 2, 3, 4, 5, 6, 7 };
    size_t sw7 = traced_reverse(t7, 7, 0);
    printf("n = 6: %zu swaps; n = 7: %zu swaps, middle element a[3] = %d untouched\n",
           sw6, sw7, t7[3]);
    int c6[] = { 8, 3, 5, 1, 9, 2 };
    array_reverse(c6, 6);
    CHECK(memcmp(c6, t6, sizeof c6) == 0, "trace agrees with array_reverse");
    CHECK(sw6 == 3 && sw7 == 3 && t7[3] == 4, "floor(n/2) swaps");

    /* Example 3.8 ---------------------------------------------------------- */
    example("3.8", "The unsigned wrap at zero");
    size_t len0 = 0;
    size_t wrapped = len0 - 1;
    printf("len = 0: len - 1 = %zu\n", wrapped);
    printf("SIZE_MAX       = %zu\n", (size_t)SIZE_MAX);
    int one[1] = { 42 };
    array_reverse(NULL, 0);
    array_reverse(one, 1);
    printf("array_reverse(NULL, 0) and array_reverse({42}, 1): no-ops, one[0] = %d\n", one[0]);
    CHECK(wrapped == SIZE_MAX && wrapped == 18446744073709551615u, "0 - 1 wraps to SIZE_MAX");
    CHECK(one[0] == 42, "length-1 reversal is a no-op");
}

/* ===========================================================================
 * 3.2 Decay
 * ========================================================================= */

static void sub_3_2(void)
{
    /* Example 3.9 ---------------------------------------------------------- */
    example("3.9", "Types before and after decay");
    int arr[10] = { 0 };
    printf("arr      : %s\n", ARR_TYPE(arr));
    printf("&arr     : %s\n", ARR_TYPE(&arr));
    printf("arr + 0  : %s\n", ARR_TYPE(arr + 0));
    printf("sizeof arr = %zu, sizeof (arr + 0) = %zu, sizeof &arr = %zu, sizeof *&arr = %zu\n",
           sizeof arr, sizeof (arr + 0), sizeof &arr, sizeof *&arr);
    CHECK(sizeof arr == 40 && sizeof (arr + 0) == 8 && sizeof &arr == 8 && sizeof *&arr == 40,
          "sizeof does not decay; + does");
    CHECK(strcmp(ARR_TYPE(arr), "int *") == 0 && strcmp(ARR_TYPE(&arr), "int (*)[10]") == 0,
          "_Generic sees the decayed and the array-pointer types");

    /* Example 3.10 --------------------------------------------------------- */
    example("3.10", "Subscripting is pointer arithmetic");
    int b[5] = { 10, 20, 30, 40, 50 };
    printf("b[3] = %d, *(b + 3) = %d, 3[b] = %d\n", b[3], *(b + 3), 3[b]);
    const char *hex = "0123456789abcdef";
    printf("\"0123456789abcdef\"[11] = '%c', 11[hex] = '%c'\n", "0123456789abcdef"[11], 11[hex]);
    CHECK(b[3] == 40 && *(b + 3) == 40 && 3[b] == 40, "three spellings, one element");
    CHECK("0123456789abcdef"[11] == 'b' && 11[hex] == 'b', "hex digit 11 is b");

    /* Example 3.11 --------------------------------------------------------- */
    example("3.11", "The parameter is a pointer");
    printf("caller: sizeof arr = %zu; inside f(int arr[10]): %s, sizeof is %zu\n",
           sizeof arr, param_is_pointer(arr) ? "int *" : "array", sizeof(int *));
    CHECK(param_is_pointer(arr), "int arr[10] parameter has type int *");
    CHECK(sizeof arr == 40 && sizeof(int *) == 8, "40 bytes outside, 8 inside");

    /* Example 3.12 --------------------------------------------------------- */
    example("3.12", "Carrying the length");
    int numbers[] = { 8, 3, 5, 1, 9, 2 };
    printf("ARRAY_LEN(numbers) = %zu\n", ARRAY_LEN(numbers));
    size_t ptr_size = sizeof(int *);
    printf("the same formula on an int *: sizeof(int *) / sizeof(int) = %zu\n",
           ptr_size / sizeof(int));
    printf("sum6(&numbers) = %ld, sizeof *(&numbers) = %zu\n",
           sum6(&numbers), sizeof *(&numbers));
    CHECK(ARRAY_LEN(numbers) == 6, "six elements");
    CHECK(ptr_size / sizeof(int) == 2, "pointer formula gives 2 on LP64");
    CHECK(sum6(&numbers) == 28 && sizeof *(&numbers) == 24, "length kept in the type");

    /* Example 3.13 --------------------------------------------------------- */
    example("3.13", "arr + 1 against &arr + 1");
    int (*whole)[10] = &arr;
    ptrdiff_t step_elem = (char *)(arr + 1) - (char *)arr;
    ptrdiff_t step_whole = (char *)(whole + 1) - (char *)whole;
    printf("arr + 1 is %td bytes on; &arr + 1 is %td bytes on\n", step_elem, step_whole);
    printf("(void *)arr == (void *)&arr: %s\n", (void *)arr == (void *)&arr ? "true" : "false");
    CHECK(step_elem == 4 && step_whole == 40, "steps of 4 and 40 bytes");
    CHECK((void *)whole == (void *)arr, "same address, different types");

    /* Example 3.14 --------------------------------------------------------- */
    example("3.14", "An array of arrays decays once");
    int m[3][3] = { { 1, 2, 3 }, { 4, 5, 6 }, { 7, 8, 9 } };
    printf("m decays to: %s\n", ARR_TYPE(m));
    printf("sizeof m = %zu, sizeof m[0] = %zu, sizeof m[0][0] = %zu\n",
           sizeof m, sizeof m[0], sizeof m[0][0]);
    printf("m + 1 steps %td bytes; m[1] + 1 steps %td bytes\n",
           (char *)(m + 1) - (char *)m, (char *)(m[1] + 1) - (char *)m[1]);
    printf("m[1][2] = %d, *(*(m + 1) + 2) = %d\n", m[1][2], *(*(m + 1) + 2));
    CHECK(strcmp(ARR_TYPE(m), "int (*)[3]") == 0, "int[3][3] decays to int (*)[3]");
    CHECK(sizeof m == 36 && sizeof m[0] == 12 && sizeof m[0][0] == 4, "36, 12, 4");
    CHECK((char *)(m + 1) - (char *)m == 12 && (char *)(m[1] + 1) - (char *)m[1] == 4, "row step 12");
    CHECK(m[1][2] == 6 && *(*(m + 1) + 2) == 6, "m[1][2] is 6");
}

/* ===========================================================================
 * 3.3 Strings
 * ========================================================================= */

static void sub_3_3(void)
{
    /* Example 3.15 --------------------------------------------------------- */
    example("3.15", "Character arrays from string literals");
    char s[] = "abc";
    char t[10] = "abc";
    char u[3] = "abc";
    printf("sizeof \"abc\" = %zu, sizeof (char *)\"abc\" = %zu\n", sizeof "abc", sizeof ((char *)"abc"));
    printf("char s[] = \"abc\":    sizeof %zu, bytes", sizeof s);
    print_bytes(s, sizeof s);
    printf("char t[10] = \"abc\":  sizeof %zu, bytes", sizeof t);
    print_bytes(t, sizeof t);
    printf("char u[3] = \"abc\":   sizeof %zu, bytes", sizeof u);
    print_bytes(u, sizeof u);
    printf("sizeof \"ab\" \"cd\" = %zu\n", sizeof "ab" "cd");
    CHECK(sizeof "abc" == 4 && sizeof ((char *)"abc") == 8, "literal is char[4]; pointer is 8");
    CHECK(sizeof s == 4 && s[3] == '\0', "s holds the terminator");
    CHECK(sizeof t == 10 && t[3] == '\0' && t[9] == '\0', "t zero-filled");
    CHECK(sizeof u == 3 && u[2] == 'c', "u has no terminator");
    CHECK(sizeof "ab" "cd" == 5, "adjacent literals concatenate");

    /* Example 3.16 --------------------------------------------------------- */
    example("3.16", "Length by scanning");
    char emb[] = "ab\0cd";
    printf("my_strlen(\"hello world\") = %zu\n", my_strlen("hello world"));
    printf("my_strlen(\"\") = %zu\n", my_strlen(""));
    printf("\"ab\\0cd\": sizeof %zu, my_strlen %zu\n", sizeof emb, my_strlen(emb));
    CHECK(my_strlen("hello world") == 11 && strlen("hello world") == 11, "11 characters");
    CHECK(my_strlen("") == 0, "empty string");
    CHECK(sizeof emb == 6 && my_strlen(emb) == 2 && strlen(emb) == 2, "embedded NUL ends it");

    /* Example 3.17 --------------------------------------------------------- */
    example("3.17", "A writable copy of a literal");
    char copy[] = "abc";
    const char *lit = "abc";
    copy[0] = 'X';
    printf("copy = \"%s\", lit = \"%s\"\n", copy, lit);
    CHECK(strcmp(copy, "Xbc") == 0 && strcmp(lit, "abc") == 0, "the array is a copy");

    /* Example 3.18 --------------------------------------------------------- */
    example("3.18", "The course's demo_strings");
    demo_strings();
    char buffer[64];
    my_strcpy(buffer, "hello");
    char *ret = my_strcat(buffer, ", world");
    CHECK(ret == buffer && strcmp(buffer, "hello, world") == 0, "copy + concat");
    CHECK(my_strlen(buffer) == 12 && sizeof buffer - 13 == 51, "12 chars + NUL, 51 bytes spare");
    CHECK(my_strcmp("apple", "banana") == -1, "a - b = -1");
    CHECK(count_vowels("programming") == 3 && count_words("the quick brown fox") == 4,
          "3 vowels, 4 words");

    /* Example 3.19 --------------------------------------------------------- */
    example("3.19", "Comparing as unsigned char");
    struct { const char *a, *b; } pairs[] = {
        { "apple", "banana" }, { "abc", "abd" }, { "abc", "ab" }, { "abc", "abc" }, { "\xff", "a" },
    };
    for (size_t i = 0; i < ARRAY_LEN(pairs); i++) {
        const char *a = pairs[i].a, *b = pairs[i].b;
        int mine = my_strcmp(a, b), lib = strcmp(a, b), naive = naive_strcmp(a, b);
        printf("%-8s %-8s my_strcmp %4d  sign(strcmp) %2d  naive signed %4d\n",
               i == 4 ? "\"\\xff\"" : a, b, mine, sign(lib), naive);
        CHECK(sign(mine) == sign(lib), "my_strcmp agrees with strcmp on pair %zu", i);
    }
    CHECK(my_strcmp("abc", "abd") == -1 && my_strcmp("abc", "ab") == 99, "'c' - '\\0' = 99");
    CHECK(my_strcmp("\xff", "a") == 255 - 97, "0xFF - 'a' = 158");
    CHECK(CHAR_MIN < 0 && naive_strcmp("\xff", "a") == -1 - 97, "signed char: -1 - 97 = -98");

    /* Example 3.20 --------------------------------------------------------- */
    example("3.20", "Bounded copies");
    const char *src = g_hello;
    char small[8];
    int need = snprintf(small, sizeof small, "%s", src);
    printf("snprintf into char[8]: \"%s\", returned %d -> %s\n",
           small, need, (size_t)need >= sizeof small ? "truncated" : "complete");
    char small2[8];
    size_t want = my_strlcpy(small2, src, sizeof small2);
    printf("my_strlcpy into char[8]: \"%s\", returned %zu\n", small2, want);
    char sn[8];
    /* GCC's -Wstringop-truncation flags exactly this call: the bound equals
     * the destination size, so the result may lack a terminator. That is
     * the behaviour this example demonstrates, so the warning is silenced. */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wstringop-truncation"
    strncpy(sn, src, sizeof sn);
#pragma GCC diagnostic pop
    printf("strncpy(d, \"hello, world\", 8): bytes");
    print_bytes(sn, sizeof sn);
    char sn2[8];
    strncpy(sn2, "hi", sizeof sn2);
    printf("strncpy(d, \"hi\", 8):           bytes");
    print_bytes(sn2, sizeof sn2);
    CHECK(need == 12 && strcmp(small, "hello, ") == 0, "snprintf keeps 7 chars, returns 12");
    CHECK(want == 12 && strcmp(small2, "hello, ") == 0, "strlcpy semantics");
    CHECK(memcmp(sn, "hello, w", 8) == 0, "strncpy leaves no terminator");
    CHECK(sn2[0] == 'h' && sn2[1] == 'i' && sn2[2] == 0 && sn2[7] == 0, "strncpy pads with zeros");

    /* Example 3.21 --------------------------------------------------------- */
    example("3.21", "Bytes scanned with strlen in the loop condition");
    static char text[100001];
    static const size_t sizes[] = { 10, 100, 1000, 2000 };
    for (size_t k = 0; k < ARRAY_LEN(sizes); k++) {
        size_t nn = sizes[k];
        memset(text, 'x', nn);
        text[nn] = '\0';
        size_t upper = 0;
        g_scanned = 0;
        for (size_t i = 0; i < counting_strlen(text); i++) upper++;
        size_t quadratic = g_scanned;
        g_scanned = 0;
        size_t len = counting_strlen(text);
        for (size_t i = 0; i < len; i++) upper++;
        printf("n = %4zu: in condition %8zu bytes, hoisted %5zu bytes\n", nn, quadratic, g_scanned);
        CHECK(quadratic == (nn + 1) * (nn + 1) && g_scanned == nn + 1 && upper == 2 * nn,
              "n=%zu: (n+1)^2 vs n+1", nn);
    }
    CHECK(2001u * 2001u == 4004001u, "n = 2000 gives 4004001");

    /* Example 3.22 --------------------------------------------------------- */
    example("3.22", "Schlemiel the painter");
    static char big[2 * 1000 + 1];
    size_t ks[] = { 10, 100, 1000 };
    for (size_t q = 0; q < ARRAY_LEN(ks); q++) {
        size_t k = ks[q];
        size_t cat = schlemiel(big, "ab", k, 0);
        char first[8];
        memcpy(first, big, 6);
        first[6] = '\0';
        size_t catlen = my_strlen(big);
        size_t end = schlemiel(big, "ab", k, 1);
        printf("k = %4zu pieces of \"ab\": strcat scans %7zu bytes, end pointer scans %zu; length %zu\n",
               k, cat, end, my_strlen(big));
        CHECK(cat == k * k && end == 0 && catlen == 2 * k && my_strlen(big) == 2 * k &&
              strcmp(first, "ababab") == 0, "k=%zu: k^2 bytes rescanned", k);
    }

    /* Example 3.23 --------------------------------------------------------- */
    example("3.23", "A length-prefixed string");
    Str st = { 0, { 0 } };
    str_append(&st, "ab", 2);
    str_append(&st, "\0", 1);
    str_append(&st, "cd", 2);
    printf("len = %zu, bytes", st.len);
    print_bytes(st.data, st.len);
    printf("strlen of the same bytes = %zu\n", strlen(st.data));
    char fill[64];
    memset(fill, 'z', sizeof fill);
    bool fits = str_append(&st, fill, 59);
    bool over = str_append(&st, "!", 1);
    printf("append 59 more: %s (len %zu); append 1 more: %s\n",
           fits ? "ok" : "refused", st.len, over ? "ok" : "refused");
    CHECK(st.len == 64 && fits && !over, "capacity enforced at 64");
    CHECK(strlen(st.data) == 2, "strlen stops at the embedded NUL");
}

/* ===========================================================================
 * 3.4 Character-level algorithms
 * ========================================================================= */

static void sub_3_4(void)
{
    /* Example 3.24 --------------------------------------------------------- */
    example("3.24", "A byte above 0x7F in a plain char");
    char c = (char)0xE9;
    char ff = (char)0xFF;
    printf("CHAR_MIN = %d, CHAR_MAX = %d\n", CHAR_MIN, CHAR_MAX);
    printf("(char)0xE9 = %d, (unsigned char) of it = %d\n", c, (unsigned char)c);
    printf("isalpha((unsigned char)c) in the \"C\" locale = %d\n", isalpha((unsigned char)c) != 0);
    printf("(char)0xFF = %d, EOF = %d, equal: %s\n", ff, EOF, ff == EOF ? "true" : "false");
    CHECK(CHAR_MIN == -128 && CHAR_MAX == 127, "plain char is signed on x86-64 Linux");
    CHECK(c == -23 && (unsigned char)c == 233 && 233 - 256 == -23, "0xE9 is -23 as char");
    CHECK(!isalpha((unsigned char)c), "not a letter in the C locale");
    CHECK(ff == EOF, "the 0xFF byte collides with EOF in a char");

    /* Example 3.25 --------------------------------------------------------- */
    example("3.25", "Case conversion and set membership");
    char shout[] = "make it loud";
    string_to_upper(shout);
    printf("string_to_upper(\"make it loud\") = \"%s\"\n", shout);
    const char *words[] = { "programming", "rhythm", "AEIOU aeiou" };
    for (size_t i = 0; i < ARRAY_LEN(words); i++) {
        printf("count_vowels(\"%s\") = %zu\n", words[i], count_vowels(words[i]));
    }
    printf("strchr(\"aeiouAEIOU\", '\\0') finds offset %td\n",
           strchr("aeiouAEIOU", '\0') - "aeiouAEIOU");
    CHECK(strcmp(shout, "MAKE IT LOUD") == 0, "uppercased");
    CHECK(count_vowels("programming") == 3 && count_vowels("rhythm") == 0 &&
          count_vowels("AEIOU aeiou") == 10, "3, 0, 10 vowels");
    CHECK(strchr("aeiouAEIOU", '\0') != NULL, "the terminator is part of every string");

    /* Example 3.26 --------------------------------------------------------- */
    example("3.26", "string_reverse at its edges");
    char hw[] = "hello, world";
    char e0[] = "";
    char e1[] = "a";
    string_reverse(hw);
    string_reverse(e0);
    string_reverse(e1);
    printf("\"hello, world\" -> \"%s\"; \"\" -> \"%s\"; \"a\" -> \"%s\"\n", hw, e0, e1);
    string_reverse(hw);
    printf("reversed twice -> \"%s\"\n", hw);
    CHECK(strcmp(hw, "hello, world") == 0, "reverse is an involution");
    CHECK(e0[0] == '\0' && strcmp(e1, "a") == 0, "edges unchanged");

    /* Example 3.27 --------------------------------------------------------- */
    example("3.27", "is_palindrome against an oracle");
    const char *cases[] = {
        "Racecar!", "hello", "A man, a plan, a canal: Panama", "", "ab", "!!", "No 'x' in Nixon",
    };
    for (size_t i = 0; i < ARRAY_LEN(cases); i++) {
        bool got = is_palindrome(cases[i]);
        printf("%-34s %s\n", cases[i][0] ? cases[i] : "(empty)", got ? "true" : "false");
        CHECK(got == palindrome_oracle(cases[i]), "oracle agrees on case %zu", i);
    }
    CHECK(is_palindrome("Racecar!") && !is_palindrome("hello") && is_palindrome("") &&
          !is_palindrome("ab") && is_palindrome("!!"), "expected verdicts");
    CHECK(is_palindrome("a!") && palindrome_guard_hits("a!") == 1,
          "for \"a!\" the j > 0 guard is reached with j == 0: it is required");

    /* Example 3.28 --------------------------------------------------------- */
    example("3.28", "count_words as a state machine");
    const char *texts[] = { "the quick brown fox", "  two   words ", "", "\tone\n", "a b c" };
    const char *shown[] = { "the quick brown fox", "  two   words ", "", "\\tone\\n", "a b c" };
    for (size_t i = 0; i < ARRAY_LEN(texts); i++) {
        size_t w = count_words(texts[i]);
        printf("count_words(\"%s\") = %zu\n", shown[i], w);
        CHECK(w == words_oracle(texts[i]), "oracle agrees on text %zu", i);
    }
    CHECK(count_words("the quick brown fox") == 4 && count_words("  two   words ") == 2 &&
          count_words("") == 0 && count_words("\tone\n") == 1 && count_words("a b c") == 3,
          "4, 2, 0, 1, 3");

    /* Example 3.29 --------------------------------------------------------- */
    example("3.29", "Bytes against code points in UTF-8");
    const char *utf[] = { "naive cafe", "na\xc3\xafve caf\xc3\xa9", "\xe2\x82\xac" "5" };
    const char *label[] = { "naive cafe (ASCII)", "naive cafe with accents", "euro sign + '5'" };
    for (size_t i = 0; i < ARRAY_LEN(utf); i++) {
        printf("%-24s bytes %2zu, code points %2zu, count_words %zu\n",
               label[i], strlen(utf[i]), utf8_count(utf[i]), count_words(utf[i]));
    }
    CHECK(strlen(utf[1]) == 12 && utf8_count(utf[1]) == 10 && count_words(utf[1]) == 2,
          "12 bytes, 10 code points, 2 words");
    CHECK(strlen(utf[2]) == 4 && utf8_count(utf[2]) == 2, "euro is 3 bytes");
    CHECK(strlen(utf[0]) == 10 && utf8_count(utf[0]) == 10, "ASCII: bytes = code points");

    /* Example 3.30 --------------------------------------------------------- */
    example("3.30", "Random differential test of my_strcmp");
    static const unsigned char alphabet[] = { 'a', 'b', 'z', 0x80, 0xE9, 0xFF };
    const size_t trials = 100000;
    size_t agree = 0, high = 0, equal = 0;
    for (size_t tr = 0; tr < trials; tr++) {
        char x[9], y[9];
        size_t lx = (size_t)(rng_next() % 9), ly = (size_t)(rng_next() % 9);
        for (size_t i = 0; i < lx; i++) x[i] = (char)alphabet[rng_next() % 6];
        for (size_t i = 0; i < ly; i++) y[i] = (char)alphabet[rng_next() % 6];
        x[lx] = '\0';
        y[ly] = '\0';
        int a = my_strcmp(x, y), b = strcmp(x, y);
        if (sign(a) == sign(b)) agree++;
        if (sign(a) != sign(naive_strcmp(x, y))) high++;
        if (a == 0) equal++;
    }
    printf("pairs %zu, sign agreements with strcmp %zu, equal pairs %zu\n", trials, agree, equal);
    printf("pairs where the naive signed version gets the sign wrong: %zu\n", high);
    CHECK(agree == trials, "my_strcmp matches strcmp in sign on every pair");
    CHECK(high > 0 && equal > 0, "the test exercises high bytes and equality");
}

/* ===========================================================================
 * Exercise answers
 * ========================================================================= */

static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 3.1 */
    double dv[7];
    CHECK(sizeof dv == 56 && (char *)&dv[5] - (char *)&dv[0] == 40, "Ex 3.1: 56 bytes, offset 40");
    /* 3.2 */
    int e2[5] = { [1] = 4, 9, [0] = 2 };
    CHECK(e2[0] == 2 && e2[1] == 4 && e2[2] == 9 && e2[3] == 0 && e2[4] == 0, "Ex 3.2: {2,4,9,0,0}");
    /* 3.4 argmax */
    {
        int nums[] = { 8, 3, 5, 1, 9, 2 };
        size_t best = 0;
        for (size_t i = 1; i < ARRAY_LEN(nums); i++) if (nums[i] > nums[best]) best = i;
        CHECK(best == 4, "Ex 3.4: argmax index 4");
    }
    /* 3.5 */
    CHECK((double)(7 / 2) == 3.0 && 7 / 2.0 == 3.5 && -7 / 2 == -3 && -7 % 2 == -1, "Ex 3.5");
    /* 3.7 rotation by three reversals */
    {
        int r[] = { 1, 2, 3, 4, 5, 6, 7 };
        size_t n = 7, k = 2;
        array_reverse(r, k);
        array_reverse(r + k, n - k);
        array_reverse(r, n);
        int want[] = { 3, 4, 5, 6, 7, 1, 2 };
        CHECK(memcmp(r, want, sizeof r) == 0, "Ex 3.7: rotate left by 2");
    }
    /* 3.8 */
    {
        static int big[1001];
        CHECK(traced_reverse(big, 1001, 0) == 500 && traced_reverse(big, 1000, 0) == 500, "Ex 3.8: 500 swaps");
    }
    /* 3.9 descending loop */
    {
        size_t visited[4], nv = 0, len = 4;
        for (size_t i = len; i-- > 0;) visited[nv++] = i;
        CHECK(nv == 4 && visited[0] == 3 && visited[3] == 0, "Ex 3.9: i-- > 0 visits 3..0");
    }
    /* 3.11 */
    CHECK("hello"[4] == 'o' && *("hello" + 1) == 'e' && 2["abc"] == 'c', "Ex 3.11: o, e, c");
    /* 3.12 struct wrapping an array copies it */
    {
        struct Wrap { int a[3]; } w1 = { { 1, 2, 3 } }, w2;
        w2 = w1;
        w1.a[0] = 99;
        CHECK(w2.a[0] == 1 && w2.a[2] == 3, "Ex 3.12: struct assignment copies the array");
    }
    /* 3.14, 3.15 */
    size_t psz = sizeof(int *);
    CHECK(psz / sizeof(int) == 2, "Ex 3.14: returns 2");
    {
        const char *names[] = { "ann", "bob", "cy" };
        CHECK(ARRAY_LEN(names) == 3 && sizeof(const char *) == 8, "Ex 3.15: 3 and 8");
    }
    /* 3.16 */
    {
        int a[4][5];
        CHECK(sizeof a == 80 && sizeof a[0] == 20 && sizeof a[0][0] == 4 &&
              (char *)(a + 1) - (char *)a == 20 && (char *)(&a + 1) - (char *)&a == 80,
              "Ex 3.16: 80, 20, 4, 20, 80");
    }
    /* 3.17 */
    {
        double grid[3][8];
        double (*p)[8] = grid;
        CHECK((char *)&p[2][7] - (char *)grid == 184, "Ex 3.17: offset 184");
    }
    /* 3.19, 3.20 */
    CHECK(sizeof "abc" == 4 && sizeof ((char *)"abc") == 8, "Ex 3.19: 4 and 8");
    CHECK(sizeof "a\0b\0" == 5 && strlen("a\0b\0") == 1, "Ex 3.20: 5 and 1");
    /* 3.22 strlcpy */
    {
        char d[6] = "xxxxx";
        CHECK(my_strlcpy(d, "hello, world", 6) == 12 && strcmp(d, "hello") == 0, "Ex 3.22: truncated");
        CHECK(my_strlcpy(d, "hi", 6) == 2 && strcmp(d, "hi") == 0, "Ex 3.22: fits");
        char untouched[1] = { 'q' };
        CHECK(my_strlcpy(untouched, "abc", 0) == 3 && untouched[0] == 'q', "Ex 3.22: size 0 writes nothing");
    }
    /* 3.23 */
    CHECK(my_strcmp("Zebra", "apple") == 'Z' - 'a' && 'Z' - 'a' == -7 &&
          my_strcmp("app", "apple") == -108 && my_strcmp("", "") == 0, "Ex 3.23: -7, -108, 0");
    /* 3.25 */
    CHECK(100001ull * 100001ull == 10000200001ull, "Ex 3.25: (n+1)^2 for n = 1e5");
    /* 3.26 */
    {
        static char buf[5 * 200 + 1];
        size_t scanned = schlemiel(buf, "abcde", 200, 0);
        CHECK(scanned == 5 * 200 * 199 / 2 + 200 && scanned == 99700, "Ex 3.26: 99700 bytes");
    }
    /* 3.27 stpcpy builds the same string */
    {
        char a1[16], a2[16];
        char *e = a1;
        e = my_stpcpy(e, "ab");
        e = my_stpcpy(e, "cd");
        e = my_stpcpy(e, "ef");
        my_strcpy(a2, "ab");
        my_strcat(a2, "cd");
        my_strcat(a2, "ef");
        CHECK(strcmp(a1, a2) == 0 && e - a1 == 6 && *e == '\0', "Ex 3.27: stpcpy chain");
    }
    /* 3.29 */
    CHECK(count_vowels("Queueing") == 5, "Ex 3.29: 5 vowels");
    /* 3.31 */
    CHECK(is_palindrome("Was it a car or a cat I saw?") && !is_palindrome("0P") &&
          is_palindrome("Ab,a"), "Ex 3.31");
    /* 3.32 */
    CHECK(pal_rec("racecar", 0, 7) && !pal_rec("racecars", 0, 8) && pal_rec("", 0, 0) &&
          pal_rec("abba", 0, 4), "Ex 3.32: recursive palindrome");
    /* 3.34 */
    CHECK(count_words("hello,world  foo") == 2, "Ex 3.34: 2 words");
    /* 3.35 */
    {
        const char *nihongo = "\xe6\x97\xa5\xe6\x9c\xac\xe8\xaa\x9e";
        CHECK(strlen(nihongo) == 9 && utf8_count(nihongo) == 3, "Ex 3.35: 9 bytes, 3 code points");
    }
    printf("(checked)\n");
}

int main(void)
{
    sub_3_1();
    sub_3_2();
    sub_3_3();
    sub_3_4();
    exercise_answers();
    return book_finish(3);
}
