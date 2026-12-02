/* ============================================================================
 * ch01.c - worked examples for Chapter 1 of the book:
 *          Fundamentals: Types, Operators and Control Flow.
 *
 * Every number quoted in book/01-fundamentals.md is printed and checked
 * here. The program includes the course's main.c (renamed main), so the
 * examples call the course's real demo_* functions.
 *
 * Nothing here executes undefined behaviour: the build runs ASan and UBSan
 * with -fno-sanitize-recover. Where the chapter discusses a UB expression,
 * this program shows the defined alternative instead.
 *
 * Build and check (from c-programming/):  make book-check CH=1
 * ========================================================================== */
#include "book_check.h"

#define main course_main
#include "../../main.c"
#undef main

#include <float.h>
#include <stdint.h>

/* C11 _Generic: the type of an expression, as a string. */
#define TYPE_NAME(x) _Generic((x),                                     \
    char: "char", signed char: "signed char",                          \
    unsigned char: "unsigned char", short: "short",                    \
    unsigned short: "unsigned short", int: "int", unsigned: "unsigned",\
    long: "long", unsigned long: "unsigned long",                      \
    long long: "long long", unsigned long long: "unsigned long long",  \
    float: "float", double: "double", long double: "long double",     \
    default: "other")

#define IS_TYPE(x, name) (strcmp(TYPE_NAME(x), (name)) == 0)

/* ---------------------------------------------------------------------------
 * Helpers
 * ------------------------------------------------------------------------- */

static uint64_t double_bits(double d)
{
    uint64_t u;
    memcpy(&u, &d, sizeof u);          /* the strict-aliasing-safe way to pun */
    return u;
}

/* Units in the last place between two finite doubles of the same sign. */
static uint64_t ulp_distance(double a, double b)
{
    uint64_t ua = double_bits(a), ub = double_bits(b);
    return ua > ub ? ua - ub : ub - ua;
}

/* Example 1.3: a loop whose only effect is its return value. */
static long long sum_to(long long n)
{
    long long s = 0;
    for (long long i = 1; i <= n; i++) {
        s += i;
    }
    return s;
}

/* Example 1.4: a volatile sink keeps a benchmark's work observable. */
static volatile long long sink;

/* Example 1.22: compiled with -O2, GCC folds the body to "return 1". */
static int plus_one_greater(int x) { return x + 1 > x; }

/* Example 1.23: overflow-checked addition, testing BEFORE the operation. */
static bool checked_add(int a, int b, int *out)
{
    if ((b > 0 && a > INT_MAX - b) || (b < 0 && a < INT_MIN - b)) return false;
    *out = a + b;
    return true;
}

/* Example 1.26: record the order in which arguments are evaluated. */
static char g_order[8];
static int g_order_len;

static int logged(char tag, int value)
{
    g_order[g_order_len++] = tag;
    return value;
}

static int add3(int a, int b, int c) { return a + b + c; }

/* Example 1.27: count how often an operand is actually evaluated. */
static int g_calls;

static bool positive_counted(int x)
{
    g_calls++;
    return x > 0;
}

/* Example 1.29: switch with stacked case labels. */
static bool is_leap(int year)
{
    return (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
}

static int days_in_month(int month, int year)
{
    switch (month) {
    case 2:
        return is_leap(year) ? 29 : 28;
    case 4: case 6: case 9: case 11:
        return 30;
    case 1: case 3: case 5: case 7: case 8: case 10: case 12:
        return 31;
    default:
        return 0;                      /* invalid month */
    }
}

/* Example 1.29: deliberate fall-through, announced by a comment. */
static void countdown_from(int level, char *buf, size_t size)
{
    buf[0] = '\0';
    size_t used = 0;
    switch (level) {
    case 3:
        used += (size_t)snprintf(buf + used, size - used, "three ");
        /* fall through */
    case 2:
        used += (size_t)snprintf(buf + used, size - used, "two ");
        /* fall through */
    case 1:
        snprintf(buf + used, size - used, "one");
        break;
    default:
        snprintf(buf, size, "nothing");
        break;
    }
}

/* Example 1.31: Collatz trajectory length (while loop, unknown trip count). */
static int collatz_steps(long long n, long long *peak)
{
    int steps = 0;
    *peak = n;
    while (n != 1) {
        n = (n % 2 == 0) ? n / 2 : 3 * n + 1;
        if (n > *peak) *peak = n;
        steps++;
    }
    return steps;
}

/* Example 1.35: a relative-plus-absolute tolerance test. */
static bool nearly_equal(double a, double b, double rel_tol, double abs_tol)
{
    double diff = fabs(a - b);
    double scale = fmax(fabs(a), fabs(b));
    return diff <= fmax(abs_tol, rel_tol * scale);
}

/* Exercise answer: floor division and floor modulo, as Python defines them. */
static int floor_div(int a, int b)
{
    int q = a / b;
    if ((a % b != 0) && ((a < 0) != (b < 0))) q--;
    return q;
}

static int floor_mod(int a, int b)
{
    int r = a % b;
    if (r != 0 && ((r < 0) != (b < 0))) r += b;
    return r;
}

/* ---------------------------------------------------------------------------
 * 1.1 Programs, compilers and the abstract machine
 * ------------------------------------------------------------------------- */

static void examples_1_1(void)
{
    example("1.1", "A first complete program");
    {
        static const int want_int[] = { -17, -6, 4, 15, 26, 37 };
        static const double want_real[] = { -160.0 / 9, -60.0 / 9, 40.0 / 9,
                                            140.0 / 9, 240.0 / 9, 340.0 / 9 };
        int k = 0;
        for (int f = 0; f <= 100; f += 20) {
            int c_int = 5 * (f - 32) / 9;            /* integer arithmetic   */
            double c_real = 5.0 * (f - 32) / 9.0;     /* floating arithmetic  */
            printf("%3d F = %4d C (int)  = %6.1f C (double)\n", f, c_int, c_real);
            CHECK(c_int == want_int[k], "integer Celsius for %d F", f);
            CHECK_CLOSE(c_real, want_real[k], 1e-15, "real Celsius");
            k++;
        }
        CHECK(k == 6, "six rows");
    }

    example("1.2", "What the preprocessor hands to the compiler");
    {
        CHAPTER("CHAPTER 1 - FUNDAMENTALS");
        int samples[] = { -7, 0, 4, 9 };
        printf("sizeof samples = %zu, sizeof samples[0] = %zu, ARRAY_LEN = %zu\n",
               sizeof samples, sizeof samples[0], ARRAY_LEN(samples));
        printf("MAX(3, 7) = %d, MIN(3, 7) = %d\n", MAX(3, 7), MIN(3, 7));
        CHECK(sizeof samples == 16 && sizeof samples[0] == 4, "4 ints of 4 bytes");
        CHECK(ARRAY_LEN(samples) == 4, "ARRAY_LEN counts 4 elements");
        CHECK(MAX(3, 7) == 7 && MIN(3, 7) == 3, "MAX and MIN");
    }

    example("1.3", "A loop the compiler may replace by a formula");
    {
        long long n = 1000000;
        long long s = sum_to(n);
        printf("sum_to(%lld) = %lld, n(n+1)/2 = %lld\n", n, s, n * (n + 1) / 2);
        CHECK(s == 500000500000LL, "sum of 1..10^6");
        CHECK(s == n * (n + 1) / 2, "Gauss's formula agrees");
    }

    example("1.4", "A volatile sink keeps the work observable");
    {
        long long s = 0;
        for (long long i = 1; i <= 1000000; i++) {
            s += i;
        }
        sink = s;                          /* a volatile store: observable */
        long long back = sink;             /* a volatile load: also observable */
        printf("stored %lld in the volatile sink and read back %lld\n", s, back);
        CHECK(back == 500000500000LL, "the sink holds the sum");
    }

    example("1.5", "One behaviour of each kind");
    {
        printf("CHAR_MIN = %d, CHAR_MAX = %d  (plain char is signed here)\n", CHAR_MIN, CHAR_MAX);
        printf("sizeof(int) = %zu, sizeof(long) = %zu, sizeof(void *) = %zu\n",
               sizeof(int), sizeof(long), sizeof(void *));
        int minus7 = -7;
        printf("-7 >> 1 = %d  (implementation-defined: GCC shifts arithmetically)\n", minus7 >> 1);
        printf("-7 / 2 = %d  (defined: C99 and later truncate toward zero)\n", minus7 / 2);
        CHECK(CHAR_MIN == SCHAR_MIN && CHAR_MAX == SCHAR_MAX, "char is signed on x86-64 Linux");
        CHECK(sizeof(int) == 4 && sizeof(long) == 8 && sizeof(void *) == 8, "LP64");
        CHECK((minus7 >> 1) == -4, "arithmetic right shift rounds toward minus infinity");
        CHECK(minus7 / 2 == -3, "division truncates toward zero");
    }

    example("1.6", "An unsigned loop bound that wraps");
    {
        size_t len = 0;
        printf("len = %zu, len - 1 = %zu (SIZE_MAX = %zu)\n", len, len - 1, (size_t)SIZE_MAX);
        CHECK(len - 1 == SIZE_MAX, "0 - 1 wraps to SIZE_MAX");
        CHECK(len - 1 == 18446744073709551615u, "SIZE_MAX is 2^64 - 1 on LP64");
        size_t lens[] = { 0, 1, 5 };
        for (size_t k = 0; k < ARRAY_LEN(lens); k++) {
            size_t trips = 0;
            for (size_t i = 0; i + 1 < lens[k]; i++) {   /* the safe form */
                trips++;
            }
            printf("len = %zu: 'i + 1 < len' runs %zu times\n", lens[k], trips);
            CHECK(trips == (lens[k] ? lens[k] - 1 : 0), "trip count is len - 1, or 0");
        }
    }
}

/* ---------------------------------------------------------------------------
 * 1.2 Types and their representations
 * ------------------------------------------------------------------------- */

static void examples_1_2(void)
{
    example("1.7", "The course's demo_data_types");
    {
        demo_data_types();
        CHECK(sizeof(char) == 1 && sizeof(int) == 4 && sizeof(unsigned) == 4, "char 1, int 4");
        CHECK(sizeof(long) == 8 && sizeof(long long) == 8, "long and long long are 8 on LP64");
        CHECK(sizeof(float) == 4 && sizeof(double) == 8 && sizeof(bool) == 1, "float 4, double 8, bool 1");
        CHECK(INT_MIN == -2147483647 - 1 && INT_MAX == 2147483647, "32-bit int range");
    }

    example("1.8", "Bit patterns of int values");
    {
        int values[] = { 42, -42, -1, INT_MAX, INT_MIN };
        for (size_t k = 0; k < ARRAY_LEN(values); k++) {
            unsigned bits = (unsigned)values[k];       /* defined: modulo 2^32 */
            printf("%11d  0x%08x  %10u\n", values[k], bits, bits);
        }
        int x = 42;
        printf("~42 + 1 = %d\n", ~x + 1);
        CHECK((unsigned)-42 == 4294967254u, "-42 is stored as 2^32 - 42");
        CHECK((unsigned)-1 == UINT_MAX, "-1 is all ones");
        CHECK((unsigned)INT_MIN == 0x80000000u, "INT_MIN is the sign bit alone");
        CHECK(~x + 1 == -42, "two's complement negation: invert and add one");
    }

    example("1.9", "Characters are small integers");
    {
        char c = 'A';
        printf("'A' = %d, 'a' - 'A' = %d, '7' - '0' = %d\n", 'A', 'a' - 'A', '7' - '0');
        printf("sizeof c = %zu, sizeof 'a' = %zu, CHAR_BIT = %d\n", sizeof c, sizeof 'a', CHAR_BIT);
        printf("type of c: %s, type of 'a': %s, type of c + 1: %s\n",
               TYPE_NAME(c), TYPE_NAME('a'), TYPE_NAME(c + 1));
        CHECK('A' == 65 && 'a' - 'A' == 32 && '7' - '0' == 7, "ASCII arithmetic");
        CHECK(sizeof c == 1 && sizeof 'a' == sizeof(int) && CHAR_BIT == 8, "sizes");
        CHECK(IS_TYPE(c, "char") && IS_TYPE('a', "int") && IS_TYPE(c + 1, "int"),
              "character constants are int; char promotes to int");
    }

    example("1.10", "Integer constants have types");
    {
        printf("%-14s %s\n", "42", TYPE_NAME(42));
        printf("%-14s %s\n", "42u", TYPE_NAME(42u));
        printf("%-14s %s\n", "1234L", TYPE_NAME(1234L));
        printf("%-14s %s\n", "2147483647", TYPE_NAME(2147483647));
        printf("%-14s %s\n", "2147483648", TYPE_NAME(2147483648));
        printf("%-14s %s\n", "0x7fffffff", TYPE_NAME(0x7fffffff));
        printf("%-14s %s\n", "0x80000000", TYPE_NAME(0x80000000));
        printf("%-14s %s\n", "-2147483648", TYPE_NAME(-2147483648));
        printf("%-14s %s\n", "3.14", TYPE_NAME(3.14));
        printf("%-14s %s\n", "3.14f", TYPE_NAME(3.14f));
        CHECK(IS_TYPE(42, "int") && IS_TYPE(42u, "unsigned") && IS_TYPE(1234L, "long"), "suffixes");
        CHECK(IS_TYPE(2147483647, "int") && IS_TYPE(2147483648, "long"), "decimal: int, then long");
        CHECK(IS_TYPE(0x7fffffff, "int") && IS_TYPE(0x80000000, "unsigned"), "hex: int, then unsigned");
        CHECK(IS_TYPE(-2147483648, "long"), "unary minus applied to a long constant");
        CHECK(IS_TYPE(3.14, "double") && IS_TYPE(3.14f, "float"), "floating constants");
    }

    example("1.11", "printf conversion specifiers");
    {
        char line[4][96];
        snprintf(line[0], sizeof line[0], "[%d] [%5d] [%-5d] [%05d] [%+d]", 42, 42, 42, 42, 42);
        snprintf(line[1], sizeof line[1], "[%x] [%X] [%o] [%#x] [%u]", 255, 255, 255, 255, 255u);
        snprintf(line[2], sizeof line[2], "[%f] [%.2f] [%e] [%g] [%g]",
                 3.14159, 3.14159, 31415.9, 0.0001, 0.00001);
        snprintf(line[3], sizeof line[3], "[%c] [%s] [%zu] [%%] [%8.3f]", 'C', "text", sizeof(double), 2.0 / 3.0);
        for (int k = 0; k < 4; k++) printf("%s\n", line[k]);
        CHECK(strcmp(line[0], "[42] [   42] [42   ] [00042] [+42]") == 0, "integer widths and flags");
        CHECK(strcmp(line[1], "[ff] [FF] [377] [0xff] [255]") == 0, "bases");
        CHECK(strcmp(line[2], "[3.141590] [3.14] [3.141590e+04] [0.0001] [1e-05]") == 0, "floating");
        CHECK(strcmp(line[3], "[C] [text] [8] [%] [   0.667]") == 0, "char, string, size_t, percent");
    }

    example("1.12", "Decoding doubles bit by bit");
    {
        double samples[] = { 1.0, -2.5, 0.1, 1e300 };
        for (size_t k = 0; k < ARRAY_LEN(samples); k++) {
            uint64_t b = double_bits(samples[k]);
            unsigned sign = (unsigned)(b >> 63);
            int biased = (int)((b >> 52) & 0x7ff);
            uint64_t frac = b & ((UINT64_C(1) << 52) - 1);
            double rebuilt = (sign ? -1.0 : 1.0) * ldexp(1.0 + ldexp((double)frac, -52), biased - 1023);
            printf("%-6g bits 0x%016llx  sign %u  exponent %4d - 1023 = %5d  fraction 0x%013llx\n",
                   samples[k], (unsigned long long)b, sign, biased, biased - 1023,
                   (unsigned long long)frac);
            CHECK(rebuilt == samples[k], "(-1)^s (1 + f/2^52) 2^(e-1023) rebuilds %g", samples[k]);
        }
        printf("DBL_MANT_DIG = %d, DBL_EPSILON = %.17g = 2^%d\n",
               DBL_MANT_DIG, DBL_EPSILON, ilogb(DBL_EPSILON));
        CHECK(double_bits(1.0) == UINT64_C(0x3ff0000000000000), "1.0 bits");
        CHECK(double_bits(-2.5) == UINT64_C(0xc004000000000000), "-2.5 bits");
        CHECK(double_bits(0.1) == UINT64_C(0x3fb999999999999a), "0.1 bits");
        CHECK(DBL_MANT_DIG == 53 && DBL_EPSILON == ldexp(1.0, -52), "53-bit significand, eps = 2^-52");
        CHECK(nextafter(1.0, 2.0) - 1.0 == DBL_EPSILON, "spacing at 1 is eps");
        CHECK(nextafter(1e6, 2e6) - 1e6 == ldexp(1.0, -33), "spacing at 1e6 is 2^-33");
    }

    example("1.13", "0.1 is not one tenth");
    {
        double a = 0.1, b = 0.2, sum = a + b;
        printf("0.1 is stored as %a = %.25f\n", 0.1, 0.1);
        printf("0.1 + 0.2 = %.17g, 0.3 = %.17g, ulp distance %llu\n",
               sum, 0.3, (unsigned long long)ulp_distance(sum, 0.3));
        printf("0.1 + 0.2 == 0.3 is %d\n", sum == 0.3);
        char hex[32];
        snprintf(hex, sizeof hex, "%a", 0.1);
        CHECK(strcmp(hex, "0x1.999999999999ap-4") == 0, "hex form of 0.1");
        CHECK(sum != 0.3 && ulp_distance(sum, 0.3) == 1, "one ulp apart");
        CHECK(sum == nextafter(0.3, 1.0), "0.1 + 0.2 is the double just above 0.3");
        CHECK(0.1 - 1.0 / 10 == 0.0, "the literal and the quotient round to the same double");
    }

    example("1.14", "Exact integers and special values");
    {
        float f24 = (float)16777217;
        double d53 = (double)9007199254740993LL;
        double nan = NAN, nz = -0.0, inf = 1.0 / nz;
        printf("(float)16777217 = %.1f, (double)9007199254740993 = %.1f\n", (double)f24, d53);
        printf("NAN == NAN is %d, -0.0 == 0.0 is %d, 1/-0.0 = %f\n", nan == nan, nz == 0.0, inf);
        printf("signbit(-0.0) = %d, isnan(NAN) = %d, isinf(1/-0.0) = %d\n",
               signbit(nz) != 0, isnan(nan) != 0, isinf(inf) != 0);
        CHECK(f24 == 16777216.0f, "float has 24 significand bits: 2^24 + 1 -> 2^24");
        CHECK((float)16777215 == 16777215.0f, "2^24 - 1 is exact in float");
        CHECK(d53 == 9007199254740992.0, "double has 53 bits: 2^53 + 1 -> 2^53");
        CHECK(nan != nan && nz == 0.0 && signbit(nz) && inf == -INFINITY,
              "NaN != NaN; -0.0 == 0.0 but 1/-0.0 == -inf");
    }
}

/* ---------------------------------------------------------------------------
 * 1.3 Operators and conversions
 * ------------------------------------------------------------------------- */

static void examples_1_3(void)
{
    example("1.15", "The course's demo_operators");
    {
        demo_operators();
        CHECK(17 / 5 == 3 && 17 % 5 == 2, "integer division and remainder");
        CHECK((double)17 / 5 == 3.4, "real division after a cast");
        int acc = 10;
        acc += 5; acc -= 3; acc *= 2; acc /= 4;
        CHECK(acc == 6, "compound assignments: 15, 12, 24, 6");
    }

    example("1.16", "Division truncates toward zero");
    {
        int as[] = { 7, -7 }, bs[] = { 2, -2 };
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                int a = as[i], b = bs[j];
                printf("%3d / %2d = %2d   %3d %% %2d = %2d   (a/b)*b + a%%b = %3d\n",
                       a, b, a / b, a, b, a % b, (a / b) * b + a % b);
                CHECK((a / b) * b + a % b == a, "division identity for %d, %d", a, b);
                CHECK(a % b == 0 || (a % b < 0) == (a < 0), "remainder takes the sign of a");
            }
        }
        CHECK(-7 / 2 == -3 && -7 % 2 == -1, "-7/2 == -3, -7%%2 == -1");
    }

    example("1.17", "Precedence surprises, parsed the way the compiler parses them");
    {
        int x = 4;
        /* Written without parentheses, each of these draws -Wparentheses.
         * The explicit forms below are exactly what the compiler parses. */
        printf("x & 1 == 0   parses as x & (1 == 0)  = %d;  (x & 1) == 0 = %d\n",
               x & (1 == 0), (x & 1) == 0);
        printf("3 < 2 < 1    parses as (3 < 2) < 1   = %d\n", (3 < 2) < 1);
        printf("1 << 2 + 1   parses as 1 << (2 + 1)  = %d;  (1 << 2) + 1 = %d\n",
               1 << (2 + 1), (1 << 2) + 1);
        CHECK((x & (1 == 0)) == 0 && ((x & 1) == 0) == 1, "& binds looser than ==");
        CHECK(((3 < 2) < 1) == 1, "comparisons chain left to right");
        CHECK((1 << (2 + 1)) == 8 && ((1 << 2) + 1) == 5, "+ binds tighter than <<");
    }

    example("1.18", "Integer promotions");
    {
        unsigned char uc1 = 200, uc2 = 100;
        short s = 1;
        unsigned short us = 1;
        printf("type of uc1 + uc2 = %s, value %d, sizeof %zu\n",
               TYPE_NAME(uc1 + uc2), uc1 + uc2, sizeof(uc1 + uc2));
        printf("stored back in an unsigned char: %d\n", (unsigned char)(uc1 + uc2));
        printf("type of (short)1 + (unsigned short)1 = %s\n", TYPE_NAME(s + us));
        printf("type of -uc1 = %s, value %d\n", TYPE_NAME(-uc1), -uc1);
        CHECK(IS_TYPE(uc1 + uc2, "int") && uc1 + uc2 == 300, "computed in int: 300");
        CHECK((unsigned char)(uc1 + uc2) == 44, "300 mod 256 = 44");
        CHECK(IS_TYPE(s + us, "int") && sizeof(uc1 + uc2) == sizeof(int), "short operands promote to int");
        CHECK(IS_TYPE(-uc1, "int") && -uc1 == -200, "unary minus also promotes");
    }

    example("1.19", "The usual arithmetic conversions");
    {
        printf("%-12s %s\n", "1u + 1L", TYPE_NAME(1u + 1L));
        printf("%-12s %s\n", "1u + 1LL", TYPE_NAME(1u + 1LL));
        printf("%-12s %s\n", "1u + 1", TYPE_NAME(1u + 1));
        printf("%-12s %s\n", "1L + 1ul", TYPE_NAME(1L + 1ul));
        printf("%-12s %s\n", "0.1f * 2", TYPE_NAME(0.1f * 2));
        printf("%-12s %s\n", "1L + 1.0", TYPE_NAME(1L + 1.0));
        int neg = -1;
        unsigned zero = 0, one = 1;
        long negl = -1;
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsign-compare"   /* the warning IS the lesson */
        int c1 = neg < zero;      /* int meets unsigned int: -1 becomes UINT_MAX  */
        int c2 = negl < one;      /* long meets unsigned int: long holds them all */
#pragma GCC diagnostic pop
        printf("-1 < 0u is %d, -1L < 1u is %d, (unsigned)-1 = %u\n", c1, c2, (unsigned)neg);
        CHECK(IS_TYPE(1u + 1L, "long") && IS_TYPE(1u + 1LL, "long long"), "rule 4 on LP64");
        CHECK(IS_TYPE(1u + 1, "unsigned") && IS_TYPE(1L + 1ul, "unsigned long"), "rule 3");
        CHECK(IS_TYPE(0.1f * 2, "float") && IS_TYPE(1L + 1.0, "double"), "rule 1");
        CHECK(c1 == 0 && (unsigned)neg == UINT_MAX, "-1 < 0u is false");
        CHECK(c2 == 1 && LONG_MAX >= (long)UINT_MAX, "-1L < 1u is true on LP64");
    }

    example("1.20", "Two unsigned shorts that overflow an int");
    {
        unsigned short us = 65535;
        long long exact = 65535LL * 65535LL;
        printf("type of us * us = %s; 65535 * 65535 = %lld > INT_MAX = %d\n",
               TYPE_NAME(us * us), exact, INT_MAX);
        uint32_t widened = (uint32_t)us * us;
        printf("(uint32_t)us * us = %u, type %s\n", widened, TYPE_NAME((uint32_t)us * us));
        CHECK(IS_TYPE(us * us, "int"), "both operands promote to signed int");
        CHECK(exact == 4294836225LL && exact > INT_MAX, "the product does not fit in int");
        CHECK(widened == 4294836225u, "widening one operand first is safe");
    }

    example("1.21", "Unsigned arithmetic wraps modulo 2^N");
    {
        unsigned big = 4000000000u, add = 500000000u;
        uint8_t small = 250;
        printf("UINT_MAX + 1u = %u, 0u - 1u = %u\n", UINT_MAX + 1u, 0u - 1u);
        printf("4000000000u + 500000000u = %u\n", big + add);
        printf("(uint8_t)(250 + 10) = %d\n", (uint8_t)(small + 10));
        CHECK(UINT_MAX + 1u == 0u && 0u - 1u == UINT_MAX, "mod 2^32");
        CHECK(big + add == 4500000000ULL - 4294967296ULL && big + add == 205032704u, "4.5e9 - 2^32");
        CHECK((uint8_t)(small + 10) == 4, "260 mod 256");
    }

    example("1.22", "What -O2 makes of x + 1 > x");
    {
        int xs[] = { 0, 41, INT_MAX - 1 };
        for (size_t k = 0; k < ARRAY_LEN(xs); k++) {
            printf("plus_one_greater(%d) = %d\n", xs[k], plus_one_greater(xs[k]));
            CHECK(plus_one_greater(xs[k]) == 1, "defined inputs give 1");
        }
        /* What wrapping hardware arithmetic would give at INT_MAX: compute it
         * in unsigned (defined) and convert back (implementation-defined). */
        int wrapped = (int)((unsigned)INT_MAX + 1u);
        printf("wrapping INT_MAX + 1 gives %d, so a wrapping x + 1 > x would be %d\n",
               wrapped, wrapped > INT_MAX);
        CHECK(wrapped == INT_MIN, "GCC reduces modulo 2^32");
    }

    example("1.23", "Checking before computing");
    {
        int r = 0;
        bool ok1 = checked_add(INT_MAX, 1, &r);
        printf("checked_add(INT_MAX, 1)  -> %s\n", ok1 ? "ok" : "refused");
        bool ok2 = checked_add(INT_MAX, -1, &r);
        printf("checked_add(INT_MAX, -1) -> %s, %d\n", ok2 ? "ok" : "refused", r);
        bool ok3 = checked_add(INT_MIN, -1, &r);
        printf("checked_add(INT_MIN, -1) -> %s\n", ok3 ? "ok" : "refused");
        CHECK(!ok1 && ok2 && !ok3, "refuses both overflows, accepts the safe sum");
        CHECK(r == INT_MAX - 1 && r == 2147483646, "INT_MAX - 1");
        int w = 0;
        bool overflowed = __builtin_add_overflow(INT_MAX, 1, &w);   /* sequence it first */
        printf("__builtin_add_overflow(INT_MAX, 1, &w) = %d, w = %d\n", overflowed, w);
        CHECK(overflowed && w == INT_MIN, "reports overflow and stores the wrapped value");
    }

    example("1.24", "Converting out-of-range values");
    {
        unsigned big = 3000000000u;
        long long converted = (int)big;
        int vals[] = { 200, 300 };
        printf("(int)3000000000u = %lld  (implementation-defined; GCC reduces mod 2^32)\n", converted);
        printf("(signed char)200 = %d, (unsigned char)300 = %d\n",
               (signed char)vals[0], (unsigned char)vals[1]);
        printf("(int)3.99 = %d, (int)-3.99 = %d\n", (int)3.99, (int)-3.99);
        CHECK(converted == 3000000000LL - 4294967296LL && converted == -1294967296LL, "mod 2^32");
        CHECK((signed char)vals[0] == -56 && (unsigned char)vals[1] == 44, "narrowing");
        CHECK((int)3.99 == 3 && (int)-3.99 == -3, "floating to integer truncates toward zero");
    }

    example("1.25", "Prefix and postfix increment");
    {
        int x = 5;
        int a = x++;                     /* a = 5, then x = 6 */
        int b = ++x;                     /* x = 7, then b = 7 */
        int c = x--;                     /* c = 7, then x = 6 */
        int d = --x;                     /* x = 5, then d = 5 */
        printf("x = 5; a = x++; b = ++x; c = x--; d = --x;\n");
        printf("a = %d, b = %d, c = %d, d = %d, x = %d\n", a, b, c, d, x);
        CHECK(a == 5 && b == 7 && c == 7 && d == 5 && x == 5, "old value vs new value");
    }

    example("1.26", "Argument evaluation order is unspecified");
    {
        g_order_len = 0;
        int s = add3(logged('a', 1), logged('b', 2), logged('c', 3));
        g_order[g_order_len] = '\0';
        printf("add3(logged a, logged b, logged c) = %d, evaluation order \"%s\"\n", s, g_order);
        CHECK(s == 6 && g_order_len == 3, "the result is defined although the order is not");
        int id1 = next_id();
        int id2 = next_id();
        int id3 = next_id();
        printf("sequenced next_id() calls: %d, %d, %d\n", id1, id2, id3);
        CHECK(id1 == 1 && id2 == 2 && id3 == 3, "separate statements fix the order");
    }

    example("1.27", "Operators that sequence: && || ?: and comma");
    {
        g_calls = 0;
        bool r1 = positive_counted(-1) && positive_counted(2);
        int calls1 = g_calls;
        g_calls = 0;
        bool r2 = positive_counted(1) || positive_counted(2);
        int calls2 = g_calls;
        g_calls = 0;
        bool r3 = positive_counted(-1) || positive_counted(2);
        int calls3 = g_calls;
        printf("f(-1) && f(2) = %d after %d call(s)\n", r1, calls1);
        printf("f(1)  || f(2) = %d after %d call(s)\n", r2, calls2);
        printf("f(-1) || f(2) = %d after %d call(s)\n", r3, calls3);
        const int *p = NULL;
        bool guarded = p != NULL && *p > 0;
        printf("p != NULL && *p > 0 with p == NULL: %d (no dereference)\n", guarded);
        int i = 5;
        i = (i++, i + 1);
        printf("i = 5; i = (i++, i + 1);  ->  i = %d\n", i);
        int m = 3, n = 7;
        int r4 = MAX(m++, n);
        int q = 9;
        int r5 = MAX(q++, n);
        printf("MAX(m++, 7) with m = 3: %d, m = %d;  with q = 9: %d, q = %d\n", r4, m, r5, q);
        CHECK(!r1 && calls1 == 1, "&& stops at the first false");
        CHECK(r2 && calls2 == 1, "|| stops at the first true");
        CHECK(r3 && calls3 == 2, "|| evaluates the right side when the left is false");
        CHECK(!guarded, "the guard protects the dereference");
        CHECK(i == 7, "the comma operator sequences its operands");
        CHECK(r4 == 7 && m == 4 && r5 == 10 && q == 11, "MAX evaluates its winner twice");
    }
}

/* ---------------------------------------------------------------------------
 * 1.4 Control flow
 * ------------------------------------------------------------------------- */

static void examples_1_4(void)
{
    example("1.28", "The course's demo_control_flow");
    {
        demo_control_flow();
        CHECK(strcmp(classify_number(-7), "negative") == 0 && strcmp(classify_number(0), "zero") == 0 &&
              strcmp(classify_number(4), "positive even") == 0 &&
              strcmp(classify_number(9), "positive odd") == 0, "classify_number");
        CHECK(strcmp(weekday_name(3), "Wednesday") == 0 && strcmp(weekday_name(9), "invalid day") == 0,
              "weekday_name");
    }

    example("1.29", "switch: stacked labels and deliberate fall-through");
    {
        int years[] = { 1900, 2000, 2024, 2025 };
        for (size_t k = 0; k < ARRAY_LEN(years); k++) {
            int total = 0;
            for (int month = 1; month <= 12; month++) total += days_in_month(month, years[k]);
            printf("%d: leap %d, February %d days, year %d days\n",
                   years[k], is_leap(years[k]), days_in_month(2, years[k]), total);
            CHECK(total == (is_leap(years[k]) ? 366 : 365), "year length");
        }
        CHECK(!is_leap(1900) && is_leap(2000) && is_leap(2024) && !is_leap(2025), "Gregorian rule");
        CHECK(days_in_month(13, 2025) == 0, "invalid month");
        char buf[64];
        for (int level = 3; level >= 0; level--) {
            countdown_from(level, buf, sizeof buf);
            printf("countdown_from(%d): %s\n", level, buf);
        }
        countdown_from(3, buf, sizeof buf);
        CHECK(strcmp(buf, "three two one") == 0, "fall-through runs the later cases");
        countdown_from(0, buf, sizeof buf);
        CHECK(strcmp(buf, "nothing") == 0, "default");
    }

    example("1.30", "The course's demo_loops");
    {
        demo_loops();
        int odd = 0;
        for (int i = 0; i < 10; i++) {
            if (i % 2 == 0) continue;
            odd++;
        }
        CHECK(odd == 5, "continue skips the five even numbers");
    }

    example("1.31", "while, break and continue at work");
    {
        long long peak = 0;
        int steps = collatz_steps(27, &peak);
        printf("Collatz from 27: %d steps, peak %lld\n", steps, peak);
        CHECK(steps == 111 && peak == 9232, "the famous 27 trajectory");

        int n = 1;
        for (;;) {
            if (n * n > 2026) break;
            n++;
        }
        printf("smallest n with n*n > 2026: %d  (45*45 = %d)\n", n, 45 * 45);
        CHECK(n == 46 && 45 * 45 == 2025, "break leaves the loop at 46");

        int sum = 0;
        for (int i = 1; i <= 100; i++) {
            if (i % 3 == 0) continue;
            sum += i;
        }
        printf("sum of 1..100 skipping multiples of 3: %d  (5050 - 3*561 = %d)\n", sum, 5050 - 3 * 561);
        CHECK(sum == 3367 && 5050 - 3 * (33 * 34 / 2) == 3367, "continue skips 33 terms");
    }

    example("1.32", "Counting loops and fenceposts");
    {
        int t1 = 0, t2 = 0, t3 = 0;
        for (int i = 3; i < 10; i++) t1++;
        for (int i = 3; i <= 10; i++) t2++;
        for (int i = 0; i < 10; i += 3) t3++;
        printf("i = 3; i < 10: %d trips   i = 3; i <= 10: %d trips   i = 0; i < 10; i += 3: %d trips\n",
               t1, t2, t3);
        CHECK(t1 == 10 - 3 && t2 == 10 - 3 + 1 && t3 == (10 + 3 - 1) / 3, "b - a, b - a + 1, ceil(10/3)");
        printf("countdown with size_t: ");
        size_t count = 0;
        for (size_t i = 5; i-- > 0;) {
            printf("%zu ", i);
            count++;
        }
        printf("(%zu values)\n", count);
        CHECK(count == 5, "i-- > 0 visits 4, 3, 2, 1, 0 and stops");
    }
}

/* ---------------------------------------------------------------------------
 * 1.5 Floating-point arithmetic in practice
 * ------------------------------------------------------------------------- */

static void examples_1_5(void)
{
    example("1.33", "Correct rounding and ties to even");
    {
        double eps = DBL_EPSILON, u = eps / 2;
        printf("eps = 2^-52 = %.17g, u = 2^-53 = %.17g\n", eps, u);
        double r1 = 1.0 + eps / 2, r2 = 1.0 + 0.75 * eps, r3 = 1.0 + 1.5 * eps;
        printf("1 + eps/2    -> 1 + %g eps\n", (r1 - 1.0) / eps);
        printf("1 + 0.75 eps -> 1 + %g eps\n", (r2 - 1.0) / eps);
        printf("1 + 1.5 eps  -> 1 + %g eps\n", (r3 - 1.0) / eps);
        CHECK(eps == ldexp(1.0, -52) && u == ldexp(1.0, -53), "eps and u");
        CHECK(r1 == 1.0, "a tie between 1 and 1 + eps goes to 1 (even)");
        CHECK(r2 == 1.0 + eps, "above the midpoint rounds up");
        CHECK(r3 == 1.0 + 2 * eps, "a tie between 1 + eps and 1 + 2 eps goes to 1 + 2 eps (even)");
    }

    example("1.34", "Addition is not associative");
    {
        double big = 1e16;
        double left = (big + 1.0) - big, right = (big - big) + 1.0;
        printf("(1e16 + 1) - 1e16 = %g, (1e16 - 1e16) + 1 = %g\n", left, right);
        printf("spacing of doubles at 1e16: %g\n", nextafter(big, 2 * big) - big);
        double tenth_sum = 0.0;
        for (int i = 0; i < 10; i++) tenth_sum += 0.1;
        printf("0.1 added ten times = %.17g\n", tenth_sum);
        printf("FLT_EVAL_METHOD = %d (0: each operation rounds to its own type)\n", (int)FLT_EVAL_METHOD);
        CHECK(left == 0.0 && right == 1.0, "the grouping changes the answer");
        CHECK(nextafter(big, 2 * big) - big == 2.0, "1e16 lies in [2^53, 2^54): spacing 2");
        CHECK(tenth_sum != 1.0 && tenth_sum == 1.0 - DBL_EPSILON / 2, "one ulp below 1");
        CHECK(FLT_EVAL_METHOD == 0, "SSE2 evaluation");
    }

    example("1.35", "Comparing doubles with a tolerance");
    {
        double sum = 0.1 + 0.2;
        printf("0.1 + 0.2 == 0.3: %d;  nearly_equal(0.1 + 0.2, 0.3, 1e-12, 0): %d\n",
               sum == 0.3, nearly_equal(sum, 0.3, 1e-12, 0.0));
        double a = 1e6, b = nextafter(a, 2e6);
        printf("neighbours at 1e6 differ by %.17g; |a - b| <= DBL_EPSILON: %d\n",
               b - a, fabs(a - b) <= DBL_EPSILON);
        printf("nearly_equal(1e-20, 0, 1e-12, 1e-15): %d;  with abs_tol 0: %d\n",
               nearly_equal(1e-20, 0.0, 1e-12, 1e-15), nearly_equal(1e-20, 0.0, 1e-12, 0.0));
        CHECK(sum != 0.3 && nearly_equal(sum, 0.3, 1e-12, 0.0), "tolerance accepts one ulp");
        CHECK(b - a == ldexp(1.0, -33) && !(fabs(a - b) <= DBL_EPSILON), "eps test is exact equality at 1e6");
        CHECK(nearly_equal(1e-20, 0.0, 1e-12, 1e-15) && !nearly_equal(1e-20, 0.0, 1e-12, 0.0),
              "near zero only the absolute tolerance helps");
    }

    example("1.36", "Catastrophic cancellation in (1 - cos x)/x^2");
    {
        double xs[] = { 1e-2, 1e-4, 1e-6, 1e-8 };
        for (size_t k = 0; k < ARRAY_LEN(xs); k++) {
            double x = xs[k];
            double naive = (1.0 - cos(x)) / (x * x);
            double stable = 2.0 * sin(x / 2) * sin(x / 2) / (x * x);
            printf("x = %.0e  naive %.17f  stable %.17f\n", x, naive, stable);
            double series = 0.5 - x * x / 24 + x * x * x * x / 720;
            CHECK(fabs(stable - series) < 1e-15, "stable form matches the Taylor series at %g", x);
        }
        double x = 1e-8;
        double naive = (1.0 - cos(x)) / (x * x);
        CHECK(cos(x) == 1.0 && naive == 0.0, "cos(1e-8) rounds to 1, so the naive form gives 0");
        double rel4 = fabs((1.0 - cos(1e-4)) / 1e-8 - (0.5 - 1e-8 / 24)) / 0.5;
        CHECK(rel4 > 1e-9 && rel4 < 1e-7, "at 1e-4 the naive form has lost about half its digits");
    }

    example("1.37", "A simulation clock: t += dt drifts");
    {
        const long steps = 10000000;
        const double dt = 0.001;
        double t = 0.0, kt = 0.0, comp = 0.0;
        float tf = 0.0f;
        for (long i = 0; i < steps; i++) {
            t += dt;
            tf += (float)dt;
            double y = dt - comp;          /* Kahan: carry the lost low bits */
            double tmp = kt + y;
            comp = (tmp - kt) - y;
            kt = tmp;
        }
        double exact = (double)steps * dt;  /* rounds to exactly 10000 */
        printf("t += 0.001, 10^7 steps: double err %.3e, float err %.3e, Kahan err %.3e\n",
               t - exact, (double)tf - exact, kt - exact);
        printf("t = n*dt at n = 10^7: %.17g\n", exact);
        printf("float spacing at 8192: %.9f, at 16384: %.9f\n",
               (double)(nextafterf(8192.0f, 1e9f) - 8192.0f), (double)(nextafterf(16384.0f, 1e9f) - 16384.0f));
        CHECK(exact == 10000.0, "n*dt rounds to the exact 10000");
        CHECK(fabs(t - exact) > 1.5e-6 && fabs(t - exact) < 1.6e-6, "double clock off by 1.6 us");
        CHECK(fabs((double)tf - exact) > 200.0 && fabs((double)tf - exact) < 230.0, "float clock off by ~220 s");
        CHECK(kt == exact, "the Kahan clock is exact here");
        CHECK(nextafterf(8192.0f, 1e9f) - 8192.0f == ldexpf(1.0f, -10), "float spacing at 8192 is 2^-10");
    }
}

/* ---------------------------------------------------------------------------
 * Exercise answers (checked, not quoted in the chapter)
 * ------------------------------------------------------------------------- */

#define BADMAX(a, b) a > b ? a : b

static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 1.1: macro without parentheses. */
    int bad = 2 * BADMAX(3, 7);
    int good = 2 * MAX(3, 7);
    printf("2 * BADMAX(3, 7) = %d, 2 * MAX(3, 7) = %d\n", bad, good);
    CHECK(bad == 7 && good == 14, "unparenthesized macro");

    /* 1.3: the scales cross at -40. */
    CHECK(9.0 * -40 / 5 + 32 == -40.0, "-40 C is -40 F");

    /* 1.5: sum_to(100) for the benchmark harness. */
    CHECK(sum_to(100) == 5050, "sum_to(100)");

    /* 1.10: ranges. */
    CHECK(SCHAR_MIN == -128 && SHRT_MAX == 32767 && UCHAR_MAX == 255, "8- and 16-bit ranges");
    CHECK(LLONG_MAX == 9223372036854775807LL, "long long max");
    /* 1.11: -128 as a byte, 0xff as signed char. */
    CHECK((unsigned char)(signed char)-128 == 0x80 && (signed char)0xff == -1, "bytes");
    /* 1.12: digit conversion. */
    const char *digits = "2026";
    int value = 0;
    for (const char *p = digits; *p; p++) value = value * 10 + (*p - '0');
    CHECK(value == 2026, "digits to int");

    /* 1.13: types of constants. */
    CHECK(IS_TYPE(4294967295, "long") && IS_TYPE(4294967295u, "unsigned") &&
          IS_TYPE(0xffffffff, "unsigned") && IS_TYPE(07, "int") && IS_TYPE('\n', "int"),
          "constants");
    CHECK(010 == 8, "octal");
    /* 1.14: printf. */
    char buf[64];
    snprintf(buf, sizeof buf, "%6.2f|%-4d|%x", 3.14159, 7, 4095);
    CHECK(strcmp(buf, "  3.14|7   |fff") == 0, "format string");

    /* 1.16: bits of 2.0 and -0.0. */
    CHECK(double_bits(2.0) == UINT64_C(0x4000000000000000) && double_bits(-0.0) == UINT64_C(0x8000000000000000),
          "2.0 and -0.0");
    /* 1.17: smallest positive integer not representable in float: 2^24 + 1. */
    CHECK((float)16777217 != 16777217.0 && (float)16777216 == 16777216.0, "2^24 + 1");
    /* 1.18: 0.5, 0.25, 0.375 exact; 0.2 not. */
    char hx[3][32];
    snprintf(hx[0], sizeof hx[0], "%a", 0.375);
    snprintf(hx[1], sizeof hx[1], "%a", 0.2);
    snprintf(hx[2], sizeof hx[2], "%a", 0.75);
    CHECK(strcmp(hx[0], "0x1.8p-2") == 0 && strcmp(hx[2], "0x1.8p-1") == 0, "dyadic fractions are exact");
    CHECK(strcmp(hx[1], "0x1.999999999999ap-3") == 0, "0.2 repeats and is rounded");

    /* 1.19: integer division table, Python-style floor division. */
    CHECK(floor_div(-7, 2) == -4 && floor_mod(-7, 2) == 1 && floor_div(7, -2) == -4 && floor_mod(7, -2) == -1,
          "floor division");
    CHECK(floor_div(7, 2) == 3 && floor_mod(-6, 3) == 0, "floor division, exact cases");
    /* 1.20: precedence. */
    int a = 6, b = 3;
    CHECK((a & b) == 2 && (a | b) == 7 && (a ^ b) == 5 && (a && b) == 1 && (a || b) == 1,
          "bitwise against logical on 6 and 3");
    /* 1.21: average of two ints without overflow. */
    int hi = INT_MAX, lo = INT_MAX - 2;
    int avg = lo + (hi - lo) / 2;
    CHECK(avg == INT_MAX - 1, "overflow-safe midpoint");

    /* 1.22: types. */
    short s = 1;
    unsigned short us = 1;
    CHECK(IS_TYPE(s + us, "int") && IS_TYPE(1u + 1L, "long"), "LP64 types");
    /* 1.23: uint8_t arithmetic. */
    uint8_t x8 = 200, y8 = 100;
    CHECK(x8 + y8 == 300 && (uint8_t)(x8 + y8) == 44 && IS_TYPE(x8 + y8, "int"), "uint8_t promotes");
    /* 1.24: strlen-1 comparison. */
    int idx = -1;
    size_t len = 3;
    CHECK((size_t)idx > len, "(size_t)-1 is huge");

    /* 1.25: unsigned loop. */
    unsigned trips = 0;
    for (unsigned i = 10; i < 11; i--) trips++;      /* stops when i wraps to UINT_MAX */
    CHECK(trips == 11, "counts 10..0 then wraps and stops");
    /* 1.26: overflow-checked multiplication. */
    int prod = 0;
    CHECK(__builtin_mul_overflow(65536, 32768, &prod) && !__builtin_mul_overflow(46340, 46340, &prod) &&
          prod == 2147395600, "mul overflow boundary");
    CHECK(46341LL * 46341 == 2147488281LL, "46341 squared");
    CHECK(46341LL * 46341 > INT_MAX && 46340LL * 46340 <= INT_MAX, "46340 is the largest square root");
    /* 1.27: abs(INT_MIN). */
    CHECK(-(long long)INT_MIN == 2147483648LL && 2147483648LL > INT_MAX, "|INT_MIN| does not fit");
    /* 1.27: conversions. */
    CHECK((unsigned char)-1 == 255 && (unsigned short)70000 == 4464 && (short)40000 == -25536, "narrowing");

    /* 1.28: x = x++ ? 1 : 2 */
    int i = 5;
    i = i++ ? 1 : 2;
    CHECK(i == 1, "x = x++ ? 1 : 2 is defined");

    /* 1.31: leap years. */
    int leaps = 0;
    for (int y = 1901; y <= 2000; y++) leaps += is_leap(y);
    CHECK(leaps == 25, "25 leap years in 1901..2000");
    /* 1.33: weekday_name on 0 and 8. */
    CHECK(strcmp(weekday_name(0), "invalid day") == 0 && strcmp(weekday_name(8), "invalid day") == 0, "default arm");

    /* 1.32: dangling else binds to the nearest if. */
    int dx = 5, dy = -1, which = 0;
    if (dx > 0) {
        if (dy > 0) which = 1;
        else which = 2;
    }
    CHECK(which == 2, "the else belongs to the inner if");

    /* 1.34: Collatz record below 100. */
    int best = 0, best_n = 0;
    for (int n = 1; n < 100; n++) {
        long long pk;
        int st = collatz_steps(n, &pk);
        if (st > best) { best = st; best_n = n; }
    }
    printf("longest Collatz trajectory below 100: n = %d, %d steps\n", best_n, best);
    CHECK(best_n == 97 && best == 118, "97 takes 118 steps");
    /* 1.35: digits of a number with do-while. */
    int digits_count = 0, num = 0;
    do { digits_count++; num /= 10; } while (num != 0);
    CHECK(digits_count == 1, "0 has one digit");
    num = 2026; digits_count = 0;
    do { digits_count++; num /= 10; } while (num != 0);
    CHECK(digits_count == 4, "2026 has four digits");
    /* 1.36: triangle of stars: total = n(n+1)/2 for n = 4. */
    int stars = 0;
    for (int r = 1; r <= 4; r++) for (int c = 1; c <= r; c++) stars++;
    CHECK(stars == 10, "4 rows of stars");

    /* 1.37: spacing and relative tolerance. */
    CHECK(nextafter(1e6, 2e6) - 1e6 < 1.2e-10 && nextafter(1e6, 2e6) - 1e6 > 1.1e-10, "spacing at 1e6");
    /* 1.38: 3 * 0.1 vs 0.3 */
    CHECK(3 * 0.1 != 0.3 && ulp_distance(3 * 0.1, 0.3) == 1, "3 * 0.1 is one ulp above 0.3");
    /* 1.39: integer-valued double counter. */
    CHECK(9007199254740992.0 + 1.0 == 9007199254740992.0, "the counter stalls at 2^53");
    float ff = 16777216.0f;
    ff += 1.0f;
    CHECK(ff == 16777216.0f, "a float counter stalls at 2^24");

    /* 1.40: Fast2Sum recovers the rounding error exactly. */
    double pairs[][2] = { { 1e16, 1.0 }, { 0.1, 0.2 }, { 1.0, -0.4 }, { 1.0, 1.0 / 3 }, { 2.5, 0.1 } };
    for (size_t k = 0; k < ARRAY_LEN(pairs); k++) {
        double pa = pairs[k][0], pb = pairs[k][1];
        double ps = pa + pb;
        double pe = pb - (ps - pa);
        /* These pairs need at most 64 bits, so long double holds a + b exactly. */
        long double exact_err = ((long double)pa + (long double)pb) - (long double)ps;
        CHECK((long double)pe == exact_err, "Fast2Sum error for pair %zu", k);
    }
    double ps = 1.0 + 1e-17;
    CHECK(ps == 1.0 && 1e-17 - (ps - 1.0) == 1e-17, "the lost addend is recovered");
    /* 1.41: dt = 1/1024 is exact. */
    double tt = 0.0;
    for (int k = 0; k < 1024 * 1000; k++) tt += 1.0 / 1024;
    CHECK(tt == 1000.0, "a power-of-two step accumulates exactly");
    /* 1.42: sqrt(x+1) - sqrt(x) */
    double xb = 1e12;
    double naive_r = sqrt(xb + 1) - sqrt(xb);
    double stable_r = 1.0 / (sqrt(xb + 1) + sqrt(xb));
    printf("sqrt(1e12+1) - sqrt(1e12): naive %.17g, stable %.17g\n", naive_r, stable_r);
    CHECK(fabs(stable_r - 5e-7) < 1e-18 && fabs(naive_r - 5e-7) > 1e-12, "rationalized form is accurate");
}

int main(void)
{
    examples_1_1();
    examples_1_2();
    examples_1_3();
    examples_1_4();
    examples_1_5();
    exercise_answers();
    return book_finish(1);
}
