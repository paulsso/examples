/*
 * ============================================================================
 *  ch11.c - worked examples for Chapter 11 of the book (Bit Manipulation)
 * ============================================================================
 *
 *  Prints every output block quoted in book/11-bit-manipulation.md and
 *  checks every number the chapter states against an independent value:
 *  a hand computation, a second method, or a limit from <limits.h>.
 *
 *  The course's own functions (set_bit, clear_bit, toggle_bit, test_bit,
 *  count_set_bits, is_power_of_two, print_binary, demo_bits) are reached by
 *  including main.c with its main() renamed, exactly as theory_examples.c
 *  does.
 *
 *  Nothing here executes undefined behaviour: every shift count is below the
 *  width of the promoted operand, every left shift is on an unsigned type,
 *  and the builtins that are undefined for 0 are never called with 0. The
 *  program runs under ASan and UBSan with -fno-sanitize-recover.
 * ============================================================================
 */

#define main course_main
#include "../../main.c"
#undef main

#include <complex.h>
#include <stdint.h>

#include "book_check.h"

#if defined(__has_include)
#if __has_include(<stdbit.h>)
#include <stdbit.h>
#define HAVE_STDBIT 1
#endif
#endif

#define BOOK_PI 3.14159265358979323846

/* ---------------------------------------------------------------------------
 * Small helpers used by several examples
 * ------------------------------------------------------------------------- */

/* print_binary with a space between groups of four bits, MSB first. */
static void print_binary_grouped(unsigned value, unsigned bits)
{
    for (unsigned i = bits; i-- > 0; ) {
        putchar(test_bit(value, i) ? '1' : '0');
        if (i % 4 == 0 && i != 0) putchar(' ');
    }
}

/* Reference popcount: test every one of the 32 positions. */
static unsigned popcount_naive(uint32_t x)
{
    unsigned c = 0;
    for (unsigned i = 0; i < 32; i++) c += (x >> i) & 1u;
    return c;
}

/* ---------------------------------------------------------------------------
 * 11.1.3 Shifts
 * ------------------------------------------------------------------------- */

/* A left shift that is defined for every count: counts >= 32 give 0. */
static uint32_t safe_shl32(uint32_t x, unsigned n)
{
    return n < 32 ? x << n : 0;
}

/* Floor division by 2^k for a signed value, without shifting a negative. */
static int floor_shr(int x, unsigned k)
{
    return x < 0 ? ~(~x >> k) : x >> k;
}

/* ---------------------------------------------------------------------------
 * 11.2 Masks, fields, bytes
 * ------------------------------------------------------------------------- */

static uint32_t low_mask(unsigned width)
{
    return width >= 32 ? UINT32_MAX : (UINT32_C(1) << width) - 1u;
}

static uint32_t field_get(uint32_t v, unsigned pos, unsigned width)
{
    return (v >> pos) & low_mask(width);
}

static uint32_t field_set(uint32_t v, unsigned pos, unsigned width, uint32_t f)
{
    uint32_t m = low_mask(width) << pos;
    return (v & ~m) | ((f << pos) & m);
}

static uint16_t rgb565_pack(unsigned r8, unsigned g8, unsigned b8)
{
    return (uint16_t)(((r8 >> 3) << 11) | ((g8 >> 2) << 5) | (b8 >> 3));
}

struct Rgb565Bits {
    unsigned r : 5;
    unsigned g : 6;
    unsigned b : 5;
};

static void mode_string(unsigned mode, char out[10])
{
    const char *letters = "rwxrwxrwx";
    for (unsigned i = 0; i < 9; i++)
        out[i] = test_bit(mode, 8 - i) ? letters[i] : '-';
    out[9] = '\0';
}

static uint32_t rotl32(uint32_t x, unsigned r)
{
    return (x << (r & 31)) | (x >> ((32 - r) & 31));
}

static uint32_t rotr32(uint32_t x, unsigned r)
{
    return (x >> (r & 31)) | (x << ((32 - r) & 31));
}

static uint32_t bswap32(uint32_t x)
{
    return ((x & 0x000000FFu) << 24) | ((x & 0x0000FF00u) << 8) |
           ((x & 0x00FF0000u) >> 8)  | ((x & 0xFF000000u) >> 24);
}

static uint16_t bswap16(uint16_t x)
{
    return (uint16_t)((x << 8) | (x >> 8));
}

static void put_u32_le(unsigned char *out, uint32_t x)
{
    for (unsigned k = 0; k < 4; k++) out[k] = (unsigned char)(x >> (8 * k));
}

static uint32_t get_u32_le(const unsigned char *in)
{
    uint32_t x = 0;
    for (unsigned k = 0; k < 4; k++) x |= (uint32_t)in[k] << (8 * k);
    return x;
}

/* ---------------------------------------------------------------------------
 * 11.3 Lowest set bit, popcount, Gray code
 * ------------------------------------------------------------------------- */

enum { FEN_N = 16 };

static void fenwick_add(long t[], unsigned n, unsigned i, long delta, unsigned *path, unsigned *len)
{
    *len = 0;
    for (; i <= n; i += i & (0u - i)) {
        t[i] += delta;
        path[(*len)++] = i;
    }
}

static long fenwick_prefix(const long t[], unsigned i, unsigned *path, unsigned *len)
{
    long s = 0;
    *len = 0;
    for (; i > 0; i -= i & (0u - i)) {
        s += t[i];
        path[(*len)++] = i;
    }
    return s;
}

/* Round up to a power of two: by count-leading-zeros, and by smearing. */
static uint32_t next_pow2_clz(uint32_t x)        /* 1 <= x <= 2^31 */
{
    return x <= 1 ? 1u : UINT32_C(1) << (32 - __builtin_clz(x - 1));
}

static uint32_t next_pow2_smear(uint32_t x)      /* 1 <= x <= 2^31 */
{
    x--;
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    return x + 1;
}

static unsigned kernighan_steps(uint32_t x)
{
    unsigned steps = 0;
    while (x != 0) {
        x &= x - 1;
        steps++;
    }
    return steps;
}

static unsigned shift_loop_steps(uint32_t x)
{
    unsigned steps = 0;
    while (x != 0) {
        x >>= 1;
        steps++;
    }
    return steps;
}

static unsigned popcount_swar(uint32_t x)
{
    x = x - ((x >> 1) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    x = (x + (x >> 4)) & 0x0F0F0F0Fu;
    return (x * 0x01010101u) >> 24;
}

static unsigned popcount_swar64(uint64_t x)
{
    x = x - ((x >> 1) & UINT64_C(0x5555555555555555));
    x = (x & UINT64_C(0x3333333333333333)) + ((x >> 2) & UINT64_C(0x3333333333333333));
    x = (x + (x >> 4)) & UINT64_C(0x0F0F0F0F0F0F0F0F);
    return (unsigned)((x * UINT64_C(0x0101010101010101)) >> 56);
}

static unsigned parity32(uint32_t x)
{
    x ^= x >> 16;
    x ^= x >> 8;
    x ^= x >> 4;
    x ^= x >> 2;
    x ^= x >> 1;
    return x & 1u;
}

static uint32_t gray_encode(uint32_t i)
{
    return i ^ (i >> 1);
}

static uint32_t gray_decode(uint32_t g)
{
    g ^= g >> 1;
    g ^= g >> 2;
    g ^= g >> 4;
    g ^= g >> 8;
    g ^= g >> 16;
    return g;
}

/* Worst position error when a reader samples a code word halfway through a
 * transition: any subset of the changing bits may already have changed. */
static unsigned worst_misread(unsigned bits, int use_gray)
{
    unsigned n = 1u << bits, worst = 0;
    for (unsigned i = 0; i + 1 < n; i++) {
        unsigned a = use_gray ? gray_encode(i) : i;
        unsigned b = use_gray ? gray_encode(i + 1) : i + 1;
        unsigned diff = a ^ b;
        for (unsigned sub = 0; sub < n; sub++) {
            if ((sub & ~diff) != 0) continue;          /* sub must be a subset of diff */
            unsigned word = a ^ sub;
            unsigned pos = use_gray ? gray_decode(word) : word;
            unsigned d1 = pos > i ? pos - i : i - pos;
            unsigned d2 = pos > i + 1 ? pos - (i + 1) : (i + 1) - pos;
            unsigned d = d1 < d2 ? d1 : d2;
            if (d > worst) worst = d;
        }
    }
    return worst;
}

/* A 64-bit bitset (Exercise answer). */
static uint64_t bs_set(uint64_t s, unsigned i)  { return s | (UINT64_C(1) << i); }
static int bs_test(uint64_t s, unsigned i)      { return (int)((s >> i) & 1u); }
static int bs_next_set(uint64_t s, unsigned from)
{
    if (from >= 64) return -1;
    uint64_t rest = s & (~UINT64_C(0) << from);
    return rest ? __builtin_ctzll(rest) : -1;
}

/* ---------------------------------------------------------------------------
 * 11.4 Bit reversal and the FFT
 * ------------------------------------------------------------------------- */

static unsigned bit_reverse(unsigned x, unsigned bits)
{
    unsigned r = 0;
    for (unsigned i = 0; i < bits; i++) r |= ((x >> i) & 1u) << (bits - 1 - i);
    return r;
}

static uint32_t reverse32(uint32_t x)
{
    x = ((x >> 1) & 0x55555555u) | ((x & 0x55555555u) << 1);
    x = ((x >> 2) & 0x33333333u) | ((x & 0x33333333u) << 2);
    x = ((x >> 4) & 0x0F0F0F0Fu) | ((x & 0x0F0F0F0Fu) << 4);
    x = ((x >> 8) & 0x00FF00FFu) | ((x & 0x00FF00FFu) << 8);
    return (x >> 16) | (x << 16);
}

/* Reversed counter: given r = rev(i), return rev(i + 1) for n = 2^bits. */
static unsigned rev_increment(unsigned r, unsigned n)
{
    unsigned bit = n >> 1;
    while (r & bit) {          /* propagate the carry from the top down */
        r ^= bit;
        bit >>= 1;
    }
    return r | bit;
}

static void dft(const double complex *x, double complex *X, unsigned n)
{
    for (unsigned k = 0; k < n; k++) {
        double complex acc = 0;
        for (unsigned j = 0; j < n; j++)
            acc += x[j] * cexp(-2.0 * BOOK_PI * I * (double)(k * j % n) / n);
        X[k] = acc;
    }
}

static unsigned long g_butterflies;

static void fft(double complex *x, unsigned n)   /* n = 2^k, in place */
{
    unsigned bits = 0;
    while ((1u << bits) < n) bits++;
    for (unsigned i = 0; i < n; i++) {
        unsigned j = bit_reverse(i, bits);
        if (j > i) { double complex t = x[i]; x[i] = x[j]; x[j] = t; }
    }
    for (unsigned len = 2; len <= n; len <<= 1) {
        for (unsigned s = 0; s < n; s += len) {
            for (unsigned k = 0; k < len / 2; k++) {
                double complex w = cexp(-2.0 * BOOK_PI * I * k / len);
                double complex u = x[s + k], t = w * x[s + k + len / 2];
                x[s + k] = u + t;
                x[s + k + len / 2] = u - t;
                g_butterflies++;
            }
        }
    }
}

/* Recursive even/odd split: the order in which leaves are reached. */
static void split_order(const unsigned *idx, unsigned n, unsigned *out, unsigned *pos)
{
    if (n == 1) {
        out[(*pos)++] = idx[0];
        return;
    }
    unsigned even[64], odd[64];
    for (unsigned i = 0; i < n / 2; i++) {
        even[i] = idx[2 * i];
        odd[i] = idx[2 * i + 1];
    }
    split_order(even, n / 2, out, pos);
    split_order(odd, n / 2, out, pos);
}

/* Print rounding noise below 1e-12 as an exact 0 (no "-0.000000"). */
static double tidy(double v)
{
    return fabs(v) < 1e-12 ? 0.0 : v;
}

static double max_abs_diff(const double complex *a, const double complex *b, unsigned n)
{
    double m = 0;
    for (unsigned i = 0; i < n; i++) m = fmax(m, cabs(a[i] - b[i]));
    return m;
}

/* ===========================================================================
 * The examples
 * ===========================================================================
 */

static void examples_11_1(void)
{
    /* Example 11.1 */
    example("11.1", "place value and hexadecimal");
    unsigned w = 0xABCDu;
    printf("0x%X = %u = ", w, w);
    print_binary_grouped(w, 16);
    printf("\n");
    printf("0xB5 = %u = ", 0xB5u);
    print_binary_grouped(0xB5u, 8);
    printf("\n");
    CHECK(w == 10u * 4096 + 11u * 256 + 12u * 16 + 13u, "0xABCD = 43981 by place value");
    CHECK(w == 43981u, "0xABCD = 43981");
    CHECK(0xB5u == 128u + 32u + 16u + 4u + 1u && 0xB5u == 181u, "0xB5 = 181");

    /* Example 11.2 */
    example("11.2", "unsigned arithmetic wraps modulo 2^N");
    unsigned width = (unsigned)(sizeof(unsigned) * CHAR_BIT);
    printf("width of unsigned  = %u bits\n", width);
    printf("UINT_MAX           = %u\n", UINT_MAX);
    printf("UINT_MAX + 1u      = %u\n", UINT_MAX + 1u);
    printf("0u - 1u            = %u\n", 0u - 1u);
    printf("3u - 5u            = %u\n", 3u - 5u);
    printf("(unsigned char)300 = %u\n", (unsigned)(unsigned char)300);
    CHECK(width == 32, "unsigned is 32 bits on LP64");
    CHECK((unsigned long long)UINT_MAX == (1ULL << 32) - 1, "UINT_MAX = 2^32 - 1");
    CHECK(UINT_MAX + 1u == 0u && 0u - 1u == UINT_MAX, "wraparound at both ends");
    CHECK(3u - 5u == 4294967294u && 3ULL - 5ULL + (1ULL << 32) == 4294967294ULL, "3 - 5 + 2^32");
    CHECK((unsigned char)300 == 44 && 300 % 256 == 44, "300 mod 256 = 44");

    /* Example 11.3 */
    example("11.3", "two's complement: -x == ~x + 1");
    const unsigned xs[] = { 1u, 5u, 0x58u, 0x80000000u };
    for (size_t i = 0; i < ARRAY_LEN(xs); i++) {
        unsigned x = xs[i];
        printf("x = 0x%08X   ~x = 0x%08X   ~x + 1 = 0x%08X   -x = 0x%08X\n",
               x, ~x, ~x + 1u, 0u - x);
        CHECK(~x + 1u == 0u - x, "-x == ~x + 1 for x = %u", x);
        CHECK(x + (~x + 1u) == 0u, "x + (-x) == 0 mod 2^32");
    }
    int m5 = -5;
    printf("(unsigned)-5 = 0x%08X = %u\n", (unsigned)m5, (unsigned)m5);
    printf("INT_MIN = %d = 0x%08X\n", INT_MIN, (unsigned)INT_MIN);
    CHECK((unsigned)m5 == 0xFFFFFFFBu && (unsigned)m5 == UINT_MAX - 4u, "(unsigned)-5 = 2^32 - 5");
    CHECK((unsigned)INT_MIN == 0x80000000u && INT_MIN == -2147483647 - 1, "INT_MIN bit pattern");
    CHECK(0u - 0x80000000u == 0x80000000u, "0x80000000 is its own negative");

    /* Example 11.4 */
    example("11.4", "AND, OR, XOR and NOT on four bits");
    unsigned a = 0xCu, b = 0xAu;
    printf("a       = "); print_binary(a, 4); printf(" (%u)\n", a);
    printf("b       = "); print_binary(b, 4); printf(" (%u)\n", b);
    printf("a & b   = "); print_binary(a & b, 4); printf(" (%u)\n", a & b);
    printf("a | b   = "); print_binary(a | b, 4); printf(" (%u)\n", a | b);
    printf("a ^ b   = "); print_binary(a ^ b, 4); printf(" (%u)\n", a ^ b);
    printf("~a & 0xF= "); print_binary(~a & 0xFu, 4); printf(" (%u)\n", ~a & 0xFu);
    printf("a ^ b ^ b = %u, a ^ a = %u\n", a ^ b ^ b, a ^ a);
    CHECK((a & b) == 8u && (a | b) == 14u && (a ^ b) == 6u && (~a & 0xFu) == 3u, "truth tables");
    CHECK((a ^ b ^ b) == a && (a ^ a) == 0u, "XOR is its own inverse");
    CHECK((a & b) + (a | b) == a + b, "a&b + a|b == a + b");

    /* Example 11.5 */
    example("11.5", "integer promotion turns ~ on a byte into a negative int");
    uint8_t c = 0x0F;
    printf("c = 0x%02X; ~c = %d (an int); (uint8_t)~c = 0x%02X = %u\n",
           (unsigned)c, ~c, (unsigned)(uint8_t)~c, (unsigned)(uint8_t)~c);
    int nc = ~c;                     /* the promoted result, held in an int */
    printf("~c == 0xF0 is %s; (uint8_t)~c == 0xF0 is %s\n",
           nc == 0xF0 ? "true" : "false", (uint8_t)~c == 0xF0 ? "true" : "false");
    uint8_t h = 0x80;
    printf("(uint32_t)h << 24 = 0x%08X\n", (unsigned)((uint32_t)h << 24));
    CHECK(~c == -16 && sizeof(~c) == sizeof(int), "~c is the int -16");
    CHECK(nc != 0xF0 && (uint8_t)~c == 0xF0, "comparison only works after the cast");
    CHECK(((uint32_t)h << 24) == 0x80000000u, "widen before shifting");

    /* Example 11.6 */
    example("11.6", "precedence: & binds looser than ==");
    unsigned flags = 6u;
    printf("flags & (1 == 0)   = %u   (how 'flags & 1 == 0' parses)\n", flags & (1 == 0));
    printf("(flags & 1) == 0   = %d   (what was meant)\n", (flags & 1u) == 0);
    printf("1u << (2 + 1)      = %u   (how '1u << 2 + 1' parses)\n", 1u << (2 + 1));
    printf("(1u << 2) + 1      = %u\n", (1u << 2) + 1);
    CHECK((flags & (1 == 0)) == 0u && ((flags & 1u) == 0) == 1, "the two parses differ");
    CHECK((1u << (2 + 1)) == 8u && ((1u << 2) + 1) == 5u, "shift is looser than +");

    /* Example 11.7 */
    example("11.7", "shifts multiply and divide by powers of two");
    printf("1u << 4      = %u\n", 1u << 4);
    printf("256u >> 3    = %u\n", 256u >> 3);
    printf("37u >> 2     = %u   (37 / 4 = %u)\n", 37u >> 2, 37u / 4);
    printf("3u << 30     = %u = 0x%08X\n", 3u << 30, 3u << 30);
    printf("3u << 31     = %u = 0x%08X   (the top 1 fell off)\n", 3u << 31, 3u << 31);
    CHECK((1u << 4) == 16u && (256u >> 3) == 32u, "1<<4 = 16, 256>>3 = 32");
    CHECK((37u >> 2) == 37u / 4 && 37u / 4 == 9u, "37 >> 2 = 9");
    CHECK((3u << 30) == 3221225472u && 3ULL * (1ULL << 30) == 3221225472ULL, "3 * 2^30");
    CHECK((3u << 31) == (unsigned)((3ULL << 31) % (1ULL << 32)) && (3u << 31) == 2147483648u,
          "3 * 2^31 mod 2^32 = 2^31");

    /* Example 11.8 */
    example("11.8", "a shift that is defined for every count");
    printf("safe_shl32(1, 31) = %u\n", (unsigned)safe_shl32(1u, 31));
    printf("safe_shl32(1, 32) = %u\n", (unsigned)safe_shl32(1u, 32));
    printf("1ull << 32        = %llu\n", 1ull << 32);
    printf("1u << (32 & 31)   = %u   (what x86 SHL computes for a count of 32)\n", 1u << (32 & 31));
    CHECK(safe_shl32(1u, 31) == 2147483648u && safe_shl32(1u, 32) == 0u && safe_shl32(5u, 99) == 0u,
          "safe shift");
    CHECK((1ull << 32) == 4294967296ull, "2^32 in a 64-bit type");
    CHECK((1u << (32 & 31)) == 1u, "count masked to 5 bits");

    /* Example 11.9 */
    example("11.9", "shifting signed values");
    int s7 = -7;
    printf("7 >> 1             = %d\n", 7 >> 1);
    printf("-7 >> 1            = %d   (implementation-defined; GCC shifts arithmetically)\n", s7 >> 1);
    printf("-7 / 2             = %d   (division truncates toward zero)\n", s7 / 2);
    printf("(unsigned)-7 >> 1  = %u\n", (unsigned)s7 >> 1);
    printf("1 << 30            = %d   (fine: 2^30 fits in int)\n", 1 << 30);
    CHECK((7 >> 1) == 3 && s7 / 2 == -3, "7>>1 = 3, -7/2 = -3");
#if defined(__GNUC__)
    CHECK((s7 >> 1) == -4, "GCC: arithmetic shift, floor(-3.5) = -4");
#endif
    CHECK(floor(-7.0 / 2.0) == -4.0, "floor(-3.5) = -4");
    CHECK(((unsigned)s7 >> 1) == 2147483644u && (UINT_MAX - 6u) / 2u == 2147483644u, "logical shift");
    CHECK((1 << 30) == 1073741824, "2^30");
}

static void examples_11_2(void)
{
    /* Example 11.10 */
    example("11.10", "demo_bits: set, clear, toggle, test");
    demo_bits();
    unsigned v = 0;
    v = set_bit(set_bit(set_bit(v, 1), 3), 5);
    CHECK(v == 2u + 8u + 32u && v == 42u, "bits 1,3,5 = 42");
    v = clear_bit(v, 3);
    CHECK(v == 34u, "clear bit 3 -> 34");
    v = toggle_bit(v, 7);
    CHECK(v == 162u && v == 34u + 128u, "toggle bit 7 -> 162");
    CHECK(test_bit(v, 5) && !test_bit(v, 6), "bit 5 set, bit 6 clear");
    CHECK(count_set_bits(0xFFu) == 8u && is_power_of_two(64) && !is_power_of_two(72), "demo facts");
    CHECK((0xABCDu & 0xFFu) == 0xCDu, "low byte");
    CHECK(toggle_bit(toggle_bit(0x1234u, 9), 9) == 0x1234u, "toggle twice = identity");

    /* Example 11.11 */
    example("11.11", "counting down with an unsigned index");
    printf("print_binary(5, 3)       -> ");
    print_binary(5u, 3);
    printf("\nprint_binary(0xABCD, 16) -> ");
    print_binary(0xABCDu, 16);
    printf("\nindices visited for bits = 8:");
    unsigned visits = 0, bits = 8;
    for (unsigned i = bits; i-- > 0; ) {
        printf(" %u", i);
        visits++;
    }
    unsigned zero_visits = 0;
    for (unsigned i = 0; i-- > 0; ) zero_visits++;
    printf("\nloop body runs for bits = 0: %u times\n", zero_visits);
    CHECK(visits == 8u && zero_visits == 0u, "8 visits, then 0 visits");
    CHECK(0u - 1u == UINT_MAX, "i-- past 0 wraps to UINT_MAX");

    /* Example 11.12 */
    example("11.12", "Unix permission bits as a flag set");
    unsigned mode = 0755;
    char str[10];
    mode_string(mode, str);
    printf("mode 0%o = %u = %s\n", mode, mode, str);
    unsigned m2 = mode | 0002;
    mode_string(m2, str);
    printf("mode | 0002   -> 0%o %s   (others may write)\n", m2, str);
    unsigned m3 = mode & ~0111u;
    mode_string(m3, str);
    printf("mode & ~0111  -> 0%o %s   (nobody may execute)\n", m3, str);
    printf("owner may write: %s; group may write: %s\n",
           (mode & 0200) ? "yes" : "no", (mode & 0020) ? "yes" : "no");
    CHECK(mode == 7u * 64 + 5u * 8 + 5u && mode == 493u, "0755 = 493");
    CHECK(m2 == 0757 && m3 == 0644, "0757 and 0644");
    mode_string(0755, str);
    CHECK(strcmp(str, "rwxr-xr-x") == 0, "0755 is rwxr-xr-x");

    /* Example 11.13 */
    example("11.13", "packing a colour into RGB565");
    uint16_t px = rgb565_pack(255, 128, 64);
    printf("rgb(255, 128, 64) -> r5 = %u, g6 = %u, b5 = %u\n", 255u >> 3, 128u >> 2, 64u >> 3);
    printf("packed = 0x%04X = ", (unsigned)px);
    print_binary_grouped(px, 16);
    printf("\n");
    printf("fields back: r = %u, g = %u, b = %u\n", (unsigned)field_get(px, 11, 5),
           (unsigned)field_get(px, 5, 6), (unsigned)field_get(px, 0, 5));
    uint32_t px2 = field_set(px, 5, 6, 63);
    printf("set green to 63 -> 0x%04X\n", (unsigned)px2);
    CHECK(px == 31u * 2048 + 32u * 32 + 8u && px == 64520u && px == 0xFC08u, "packed value");
    CHECK(field_get(px, 11, 5) == 31u && field_get(px, 5, 6) == 32u && field_get(px, 0, 5) == 8u,
          "fields round-trip");
    CHECK(px2 == 0xFFE8u && px2 == 31u * 2048 + 63u * 32 + 8u, "green = 63");
    CHECK(field_set(0u, 0, 32, 0xDEADBEEFu) == 0xDEADBEEFu && low_mask(32) == UINT32_MAX,
          "width-32 field");

    /* Example 11.14 */
    example("11.14", "the same colour as a struct with bit-fields");
    struct Rgb565Bits s;
    memset(&s, 0, sizeof s);
    s.r = 31;
    s.g = 32;
    s.b = 8;
    uint32_t raw = 0;
    memcpy(&raw, &s, sizeof s < sizeof raw ? sizeof s : sizeof raw);
    printf("sizeof(struct Rgb565Bits) = %zu\n", sizeof s);
    printf("bytes as a little-endian word: 0x%08X\n", (unsigned)raw);
    printf("r sits in bits 0-4, g in 5-10, b in 11-15: 0x%04X\n",
           (unsigned)(31u | (32u << 5) | (8u << 11)));
    CHECK(sizeof s == sizeof(unsigned), "GCC x86-64: one unsigned allocation unit");
#if defined(__GNUC__) && defined(__x86_64__)
    CHECK(raw == (31u | (32u << 5) | (8u << 11)) && raw == 0x441Fu, "GCC x86-64 allocates from bit 0");
#endif
    CHECK(raw != px, "bit-field layout differs from the RGB565 convention");

    /* Example 11.15 */
    example("11.15", "bytes by shifting versus bytes in memory");
    uint32_t x = 0x12345678u;
    printf("by shifting:  ");
    for (unsigned k = 0; k < 4; k++) printf(" %02X", (unsigned)((x >> (8 * k)) & 0xFFu));
    printf("   (byte k = (x >> 8k) & 0xFF, k = 0..3)\n");
    const unsigned char *p = (const unsigned char *)&x;
    printf("in memory:     %02X %02X %02X %02X   (p[0] .. p[3], p = (unsigned char *)&x)\n",
           (unsigned)p[0], (unsigned)p[1], (unsigned)p[2], (unsigned)p[3]);
    unsigned char buf[4];
    put_u32_le(buf, x);
    printf("put_u32_le:    %02X %02X %02X %02X; get_u32_le -> 0x%08X\n",
           (unsigned)buf[0], (unsigned)buf[1], (unsigned)buf[2], (unsigned)buf[3],
           (unsigned)get_u32_le(buf));
    CHECK(((x >> 0) & 0xFFu) == 0x78u && ((x >> 24) & 0xFFu) == 0x12u, "shift bytes");
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    CHECK(p[0] == 0x78 && p[3] == 0x12, "x86-64 is little-endian");
#endif
    CHECK(buf[0] == 0x78 && buf[3] == 0x12 && get_u32_le(buf) == x, "explicit encoding round-trips");

    /* Example 11.16 */
    example("11.16", "rotations and byte swaps");
    printf("rotl32(0x80000001, 1) = 0x%08X\n", (unsigned)rotl32(0x80000001u, 1));
    printf("rotl32(0x12345678, 8) = 0x%08X\n", (unsigned)rotl32(0x12345678u, 8));
    printf("rotr32(0x12345678, 8) = 0x%08X\n", (unsigned)rotr32(0x12345678u, 8));
    printf("rotl32(0x12345678, 0) = 0x%08X\n", (unsigned)rotl32(0x12345678u, 0));
    printf("bswap32(0x12345678)   = 0x%08X\n", (unsigned)bswap32(0x12345678u));
    CHECK(rotl32(0x80000001u, 1) == 3u, "rotate carries the top bit round");
    CHECK(rotl32(0x12345678u, 8) == 0x34567812u && rotr32(0x12345678u, 8) == 0x78123456u, "rot 8");
    CHECK(rotl32(0x12345678u, 0) == 0x12345678u, "rot 0 is the identity, no UB");
    CHECK(bswap32(0x12345678u) == 0x78563412u, "bswap");
#if defined(__GNUC__)
    CHECK(bswap32(0x12345678u) == __builtin_bswap32(0x12345678u), "matches the builtin");
#endif
    bool rot_ok = true;
    for (uint32_t i = 0; i < 4096; i++) {
        uint32_t y = i * 0x9E3779B1u;
        for (unsigned r = 0; r < 32; r++) rot_ok &= rotr32(rotl32(y, r), r) == y;
    }
    CHECK(rot_ok, "rotr undoes rotl for every count");
}

static void examples_11_3(void)
{
    /* Example 11.17 */
    example("11.17", "x & (x - 1) clears the lowest set bit");
    unsigned x = 0x58u;
    unsigned steps = 0;
    while (x != 0) {
        printf("x = ");
        print_binary_grouped(x, 8);
        printf(" (0x%02X)   x - 1 = ", x);
        print_binary_grouped(x - 1, 8);
        printf("   x & (x - 1) = ");
        print_binary_grouped(x & (x - 1), 8);
        printf("\n");
        x &= x - 1;
        steps++;
    }
    printf("steps to reach 0: %u\n", steps);
    unsigned pow_count = 0;
    for (unsigned v = 0; v <= 65536u; v++) pow_count += is_power_of_two(v);
    printf("is_power_of_two: 64 %s, 72 %s, 0 %s; powers of two in [0, 65536]: %u\n",
           is_power_of_two(64) ? "true" : "false", is_power_of_two(72) ? "true" : "false",
           is_power_of_two(0) ? "true" : "false", pow_count);
    CHECK((0x58u & 0x57u) == 0x50u && (0x50u & 0x4Fu) == 0x40u && (0x40u & 0x3Fu) == 0u, "chain");
    CHECK(steps == 3u && steps == popcount_naive(0x58u), "steps = popcount");
    CHECK(pow_count == 17u, "2^0 .. 2^16");
    CHECK(!is_power_of_two(0) && (0u & (0u - 1u)) == 0u, "0 passes the bit test, fails the != 0 test");

    /* Example 11.18 */
    example("11.18", "x & -x and a Fenwick tree");
    unsigned y = 0x58u;
    printf("x = 0x%02X, -x = 0x%08X, x & -x = 0x%02X\n", y, 0u - y, y & (0u - y));
    CHECK((y & (0u - y)) == 0x08u, "isolate lowest set bit");
    long a[9] = { 0, 5, 2, 9, 1, 7, 3, 8, 6 };
    long t[FEN_N + 1] = { 0 };
    unsigned path[32], len;
    const unsigned n = 8;
    for (unsigned i = 1; i <= n; i++) fenwick_add(t, n, i, a[i], path, &len);
    printf("a[1..8]     =");
    for (unsigned i = 1; i <= n; i++) printf(" %ld", a[i]);
    printf("\nprefix sums =");
    long naive = 0;
    bool pre_ok = true;
    for (unsigned i = 1; i <= n; i++) {
        long s = fenwick_prefix(t, i, path, &len);
        naive += a[i];
        pre_ok &= s == naive;
        printf(" %ld", s);
    }
    printf("\n");
    long s7 = fenwick_prefix(t, 7, path, &len);
    printf("prefix(7) = %ld reads t[] at", s7);
    for (unsigned k = 0; k < len; k++) printf(" %u", path[k]);
    printf("\n");
    CHECK(pre_ok, "Fenwick prefix sums equal naive sums");
    CHECK(s7 == 35 && len == 3 && path[0] == 7 && path[1] == 6 && path[2] == 4, "7 -> 6 -> 4");
    fenwick_add(t, n, 3, 10, path, &len);
    printf("add 10 to a[3]: updates t[] at");
    for (unsigned k = 0; k < len; k++) printf(" %u", path[k]);
    long p8 = fenwick_prefix(t, 8, path, &len);
    long p2 = fenwick_prefix(t, 2, path, &len);
    printf("; now prefix(8) = %ld, prefix(2) = %ld\n", p8, p2);
    CHECK(p8 == 51 && p2 == 7, "update touches only ranges containing 3");
    fenwick_add(t, n, 3, 0, path, &len);
    CHECK(len == 3 && path[0] == 3 && path[1] == 4 && path[2] == 8, "3 -> 4 -> 8");
    /* t[i] covers (i - lowbit(i), i] */
    CHECK(t[6] == a[5] + a[6] && t[4] == a[1] + a[2] + a[3] + 10 + a[4] && t[7] == a[7], "ranges");

    /* Example 11.19 */
    example("11.19", "counting trailing and leading zeros");
    unsigned z = 0x58u;
    printf("ctz(0x58) = %d, clz(0x58) = %d, floor(log2(0x58)) = %d\n",
           __builtin_ctz(z), __builtin_clz(z), 31 - __builtin_clz(z));
    printf("popcount((x & -x) - 1) = %u\n", popcount_naive((z & (0u - z)) - 1u));
    printf("next power of two: 1 -> %u, 64 -> %u, 65 -> %u, 100 -> %u, 1000 -> %u\n",
           (unsigned)next_pow2_clz(1), (unsigned)next_pow2_clz(64), (unsigned)next_pow2_clz(65),
           (unsigned)next_pow2_clz(100), (unsigned)next_pow2_clz(1000));
    CHECK(__builtin_ctz(z) == 3 && __builtin_clz(z) == 25, "ctz 3, clz 25");
    CHECK(31 - __builtin_clz(z) == (int)floor(log2(88.0)), "floor(log2(88)) = 6");
    CHECK(popcount_naive((z & (0u - z)) - 1u) == 3u, "portable ctz");
    CHECK(next_pow2_clz(100) == 128u && next_pow2_clz(64) == 64u && next_pow2_clz(65) == 128u &&
          next_pow2_clz(1000) == 1024u && next_pow2_clz(1) == 1u, "round up");
    bool np_ok = true;
    for (uint32_t v = 1; v <= 65536u; v++) {
        uint32_t p2v = next_pow2_clz(v);
        np_ok &= p2v == next_pow2_smear(v) && is_power_of_two(p2v) && p2v >= v && (p2v == 1 || p2v / 2 < v);
    }
    CHECK(np_ok, "clz and smear agree on 1..65536");
    CHECK(next_pow2_smear(0x80000000u) == 0x80000000u, "largest valid input");

    /* Example 11.20 */
    example("11.20", "Kernighan's loop runs once per set bit");
    const uint32_t ws[] = { 0x00000000u, 0x000000FFu, 0x00000058u, 0x80000000u, 0xFFFFFFFFu };
    printf("     value    popcount  Kernighan steps  shift-loop steps\n");
    for (size_t i = 0; i < ARRAY_LEN(ws); i++) {
        printf("0x%08X  %8u  %15u  %16u\n", (unsigned)ws[i], count_set_bits(ws[i]),
               kernighan_steps(ws[i]), shift_loop_steps(ws[i]));
        CHECK(kernighan_steps(ws[i]) == popcount_naive(ws[i]), "steps = popcount");
        CHECK(count_set_bits(ws[i]) == popcount_naive(ws[i]), "course function agrees");
    }
    unsigned long long ksum = 0, ssum = 0;
    for (uint32_t v = 0; v < 65536u; v++) {
        ksum += kernighan_steps(v);
        ssum += shift_loop_steps(v);
    }
    printf("mean over all 16-bit values: Kernighan %.6f, shift loop %.6f\n",
           ksum / 65536.0, ssum / 65536.0);
    CHECK(ksum == 16ull * 32768ull, "mean popcount of 16-bit words is 8");
    CHECK(ssum == 15ull * 65536ull + 1ull, "sum (k+1) 2^k = (n-1) 2^n + 1");
    CHECK(shift_loop_steps(0x58u) == 7u && shift_loop_steps(0x80000000u) == 32u, "shift loop");

    /* Example 11.21 */
    example("11.21", "SWAR popcount, one step at a time");
    uint32_t w = 0xDEADBEEFu;
    uint32_t s1 = w - ((w >> 1) & 0x55555555u);
    uint32_t s2 = (s1 & 0x33333333u) + ((s1 >> 2) & 0x33333333u);
    uint32_t s3 = (s2 + (s2 >> 4)) & 0x0F0F0F0Fu;
    uint32_t s4 = s3 * 0x01010101u;
    printf("x                        = 0x%08X\n", (unsigned)w);
    printf("2-bit counts             = 0x%08X\n", (unsigned)s1);
    printf("4-bit counts             = 0x%08X\n", (unsigned)s2);
    printf("byte counts              = 0x%08X\n", (unsigned)s3);
    printf("x * 0x01010101           = 0x%08X\n", (unsigned)s4);
    printf("top byte = popcount      = %u\n", (unsigned)(s4 >> 24));
    CHECK((s4 >> 24) == 24u && popcount_naive(w) == 24u, "popcount(0xDEADBEEF) = 24");
    CHECK(s3 == 0x06050607u && 6 + 5 + 6 + 7 == 24, "byte counts of DE AD BE EF");
    CHECK(popcount_naive(0xDEu) == 6 && popcount_naive(0xADu) == 5 && popcount_naive(0xBEu) == 6 &&
          popcount_naive(0xEFu) == 7, "per-byte popcounts");
    for (unsigned f = 0; f < 4; f++) CHECK(f - (f >> 1) == popcount_naive(f), "2-bit field %u", f);

    /* Example 11.22 */
    example("11.22", "three popcounts agree on 65,536 words");
    unsigned agree = 0;
    unsigned long long total = 0;
    for (uint32_t v = 0; v < 65536u; v++) {
        uint32_t ww = v * 0x9E3779B1u;
        unsigned k = count_set_bits(ww), s = popcount_swar(ww);
        unsigned b = (unsigned)__builtin_popcount(ww);
        bool same = k == s && s == b && b == popcount_naive(ww);
#ifdef HAVE_STDBIT
        same = same && (unsigned)stdc_count_ones(ww) == b;
#endif
        agree += same;
        total += k;
    }
    printf("words agreeing: %u of 65536; set bits %llu, mean %.4f per word\n",
           agree, total, total / 65536.0);
    CHECK(agree == 65536u, "all agree");
    bool prime = true;
    for (uint32_t d = 2; d <= 65536u; d++) prime &= 0x9E3779B1u % d != 0;
    CHECK(prime && 0x9E3779B1u == 2654435761u, "0x9E3779B1 is prime");
    CHECK(fabs(4294967296.0 / ((1.0 + sqrt(5.0)) / 2.0) - 2654435761.0) < 10.0, "near 2^32/phi");
    CHECK(fabs(total / 65536.0 - 16.0) < 0.1, "mean near 16 for well-mixed words");
    uint64_t big = UINT64_C(0xDEADBEEFCAFEBABE);
    CHECK(popcount_swar64(big) == (unsigned)__builtin_popcountll(big), "64-bit SWAR");
}

static void examples_11_3b(void)
{
    /* Example 11.23 */
    example("11.23", "the 3-bit reflected Gray code");
    printf("i  binary  gray   bit that changes from the previous code\n");
    bool one_bit = true;
    for (unsigned i = 0; i < 8; i++) {
        unsigned g = gray_encode(i);
        printf("%u  ", i);
        print_binary(i, 3);
        printf("     ");
        print_binary(g, 3);
        if (i == 0) {
            printf("    -\n");
        } else {
            unsigned d = g ^ gray_encode(i - 1);
            printf("    %d\n", __builtin_ctz(d));
            one_bit &= is_power_of_two(d);
        }
    }
    printf("wrap-around 7 -> 0 changes %u bit\n", popcount_naive(gray_encode(7) ^ gray_encode(0)));
    CHECK(one_bit, "successive codes differ in one bit");
    CHECK(popcount_naive(gray_encode(7) ^ gray_encode(0)) == 1u, "cyclic");
    CHECK(gray_encode(4) == 6u && gray_encode(7) == 4u && gray_encode(5) == 7u, "table entries");

    /* Example 11.24 */
    example("11.24", "decoding, and why encoders use Gray code");
    bool dec_ok = true, adj_ok = true;
    for (uint32_t i = 0; i < 65536u; i++) {
        dec_ok &= gray_decode(gray_encode(i)) == i;
        if (i + 1 < 65536u) adj_ok &= popcount_naive(gray_encode(i) ^ gray_encode(i + 1)) == 1u;
    }
    printf("decode(encode(i)) == i for all 65536 16-bit i: %s\n", dec_ok ? "yes" : "no");
    printf("all 65535 steps change exactly one bit: %s\n", adj_ok ? "yes" : "no");
    printf("3-bit wheel, worst misread mid-transition: binary %u positions, Gray %u\n",
           worst_misread(3, 0), worst_misread(3, 1));
    printf("8-bit wheel, worst misread mid-transition: binary %u positions, Gray %u\n",
           worst_misread(8, 0), worst_misread(8, 1));
    CHECK(dec_ok && adj_ok, "Gray code round trip and adjacency");
    CHECK(worst_misread(3, 0) == 3u && worst_misread(3, 1) == 0u, "3-bit wheel");
    CHECK(worst_misread(8, 0) == 127u && worst_misread(8, 1) == 0u, "8-bit wheel");
}

static void examples_11_4(void)
{
    /* Example 11.25 */
    example("11.25", "the bit-reversal permutation for N = 16");
    printf("i    :");
    for (unsigned i = 0; i < 16; i++) printf(" %2u", i);
    printf("\nrev i:");
    unsigned swaps = 0, fixed = 0;
    bool invol = true;
    for (unsigned i = 0; i < 16; i++) {
        unsigned r = bit_reverse(i, 4);
        printf(" %2u", r);
        swaps += r > i;
        fixed += r == i;
        invol &= bit_reverse(r, 4) == i;
    }
    printf("\nbit_reverse(1, 4 bits) = %u; fixed points %u; swaps needed %u\n",
           bit_reverse(1, 4), fixed, swaps);
    CHECK(bit_reverse(1, 4) == 8u && bit_reverse(3, 4) == 12u && bit_reverse(11, 4) == 13u, "entries");
    CHECK(invol, "reversal is its own inverse");
    CHECK(fixed == 4u && swaps == 6u && fixed + 2 * swaps == 16u, "4 fixed, 6 swaps");

    /* Example 11.26 */
    example("11.26", "reversing a 32-bit word in five steps");
    printf("reverse32(0x00000001) = 0x%08X\n", (unsigned)reverse32(1u));
    printf("reverse32(0x12345678) = 0x%08X\n", (unsigned)reverse32(0x12345678u));
    bool rv_ok = true;
    for (uint32_t v = 0; v < 65536u; v++) {
        uint32_t ww = v * 0x9E3779B1u;
        rv_ok &= reverse32(ww) == bit_reverse(ww, 32) && reverse32(reverse32(ww)) == ww;
    }
    printf("agrees with the 32-step loop on 65536 words: %s\n", rv_ok ? "yes" : "no");
    printf("bit_reverse(5, 4) = reverse32(5) >> 28 = %u\n", (unsigned)(reverse32(5u) >> 28));
    CHECK(reverse32(1u) == 0x80000000u && reverse32(0x12345678u) == 0x1E6A2C48u, "reverse32");
    CHECK(rv_ok, "loop and swap agree");
    CHECK((reverse32(5u) >> 28) == bit_reverse(5, 4) && bit_reverse(5, 4) == 10u, "short reversal");

    /* Example 11.27 */
    example("11.27", "the DFT of an impulse and of a constant");
    enum { N8 = 8 };
    double complex xin[N8], Xout[N8];
    for (unsigned i = 0; i < N8; i++) xin[i] = (i == 0);
    dft(xin, Xout, N8);
    printf("impulse:  |X| =");
    bool flat = true;
    for (unsigned k = 0; k < N8; k++) {
        printf(" %.3f", cabs(Xout[k]));
        flat &= fabs(cabs(Xout[k]) - 1.0) < 1e-14;
    }
    for (unsigned i = 0; i < N8; i++) xin[i] = 1;
    dft(xin, Xout, N8);
    printf("\nconstant: |X| =");
    bool single = true;
    for (unsigned k = 0; k < N8; k++) {
        printf(" %.3f", cabs(Xout[k]));
        single &= fabs(cabs(Xout[k]) - (k == 0 ? 8.0 : 0.0)) < 1e-13;
    }
    printf("\n");
    CHECK(flat, "impulse -> flat spectrum");
    CHECK(single, "constant -> single bin of height N");
    printf("complex multiplications: N^2 = %u for N = 8\n", N8 * N8);
    CHECK(N8 * N8 == 64, "64 multiplications");

    /* Example 11.28 */
    example("11.28", "recursive even/odd splitting produces bit-reversed order");
    unsigned idx[16], order[16], pos = 0;
    for (unsigned i = 0; i < 8; i++) idx[i] = i;
    split_order(idx, 8, order, &pos);
    printf("N = 8:  leaves in order:");
    for (unsigned i = 0; i < 8; i++) printf(" %u", order[i]);
    printf("\n        bit_reverse(i,3):");
    bool match = true;
    for (unsigned i = 0; i < 8; i++) {
        printf(" %u", bit_reverse(i, 3));
        match &= order[i] == bit_reverse(i, 3);
    }
    printf("\n");
    for (unsigned i = 0; i < 16; i++) idx[i] = i;
    pos = 0;
    split_order(idx, 16, order, &pos);
    bool match16 = true;
    for (unsigned i = 0; i < 16; i++) match16 &= order[i] == bit_reverse(i, 4);
    printf("N = 16: leaves match bit_reverse(i, 4): %s\n", match16 ? "yes" : "no");
    CHECK(match && match16, "split order = bit-reversed order");

    /* Example 11.29 */
    example("11.29", "a two-tone signal through the FFT");
    enum { NF = 16 };
    double complex x[NF], X[NF], Xd[NF];
    for (unsigned i = 0; i < NF; i++)
        x[i] = X[i] = sin(2 * BOOK_PI * 3 * i / NF) + 0.5 * cos(2 * BOOK_PI * 5 * i / NF);
    g_butterflies = 0;
    fft(X, NF);
    dft(x, Xd, NF);
    double err = max_abs_diff(X, Xd, NF);
    printf("|X[k]|, k = 0..7 : ");
    for (unsigned k = 0; k < NF; k++) {
        if (k == 8) printf("\n|X[k]|, k = 8..15: ");
        printf("%s%.3f", k % 8 ? " " : "", cabs(X[k]));
    }
    printf("\n|X[3]| = %.6f, |X[5]| = %.6f, |X[11]| = %.6f, |X[13]| = %.6f\n",
           cabs(X[3]), cabs(X[5]), cabs(X[11]), cabs(X[13]));
    printf("X[3] = %.6f %+.6fi, X[5] = %.6f %+.6fi\n", tidy(creal(X[3])), tidy(cimag(X[3])),
           tidy(creal(X[5])), tidy(cimag(X[5])));
    printf("FFT vs naive DFT max error below 1e-13: %s; butterflies: %lu\n",
           err < 1e-13 ? "yes" : "no", g_butterflies);
    CHECK_CLOSE(cabs(X[3]), NF / 2.0, 1e-12, "|X3| = N/2 = 8");
    CHECK_CLOSE(cabs(X[5]), 0.5 * NF / 2.0, 1e-12, "|X5| = 0.5 N/2 = 4");
    CHECK_CLOSE(cabs(X[13]), 8.0, 1e-12, "mirror bin 13");
    CHECK_CLOSE(cabs(X[11]), 4.0, 1e-12, "mirror bin 11");
    CHECK_CLOSE(cimag(X[3]), -8.0, 1e-12, "sine -> imaginary -N/2");
    CHECK_CLOSE(creal(X[5]), 4.0, 1e-12, "cosine -> real 0.5 N/2");
    CHECK(err < 1e-13, "FFT matches DFT");
    CHECK(g_butterflies == (NF / 2) * 4, "N/2 log2 N = 32 butterflies");
    double others = 0;
    for (unsigned k = 0; k < NF; k++)
        if (k != 3 && k != 5 && k != 11 && k != 13) others = fmax(others, cabs(X[k]));
    CHECK(others < 1e-13, "all other bins are zero");

    /* Example 11.30 */
    example("11.30", "Parseval's theorem and the operation count");
    double e_time = 0, e_freq = 0;
    for (unsigned k = 0; k < NF; k++) {
        e_time += creal(x[k] * conj(x[k]));
        e_freq += creal(X[k] * conj(X[k]));
    }
    printf("sum|x|^2 = %.6f, sum|X|^2/N = %.6f\n", e_time, e_freq / NF);
    CHECK_CLOSE(e_time, 10.0, 1e-12, "N (1/2 + 0.25/2) = 10");
    CHECK_CLOSE(e_freq / NF, 10.0, 1e-12, "Parseval");
    CHECK_CLOSE(e_freq, 8.0 * 8.0 * 2 + 4.0 * 4.0 * 2, 1e-12, "2*64 + 2*16 = 160");
    printf("      N   butterflies (N/2)log2N   DFT products N^2      ratio\n");
    for (unsigned lg = 4; lg <= 20; lg += 4) {
        unsigned long nn = 1ul << lg;
        unsigned long bf = nn / 2 * lg, dp = nn * nn;
        printf("%7lu   %22lu   %16lu   %8.1f\n", nn, bf, dp, (double)dp / bf);
        CHECK_CLOSE((double)dp / bf, 2.0 * nn / lg, 1e-12, "ratio 2N / log2 N");
    }
    /* The counted butterflies of a real transform match the formula. */
    enum { NB = 1024 };
    double complex *big = malloc(NB * sizeof *big);
    double complex *bigd = malloc(NB * sizeof *bigd);
    if (big && bigd) {
        for (unsigned i = 0; i < NB; i++) big[i] = bigd[i] = cos(0.01 * i * i);
        g_butterflies = 0;
        fft(big, NB);
        CHECK(g_butterflies == 5120ul, "N = 1024: 5120 butterflies counted");
    }
    free(big);
    free(bigd);
}

static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");
    /* 11.1.1 */
    CHECK(200u == 0xC8u && 200u == 128u + 64u + 8u, "Ex 11.1: 200 = 0xC8 = 1100 1000");
    CHECK(0x2Fu == 47u, "Ex 11.1: 0x2F = 47");
    CHECK((unsigned char)-1 == 255 && (unsigned short)70000 == 4464, "Ex 11.2");
    CHECK(~0u + 1u == 0u, "Ex 11.3: -0 == 0");
    unsigned big = 0xFFFFFFFBu;
    CHECK((int)big == -5, "extra check: GCC converts modulo 2^32");
    /* 11.1.2 */
    CHECK((0x5Au & 0x3Cu) == 0x18u && (0x5Au | 0x3Cu) == 0x7Eu && (0x5Au ^ 0x3Cu) == 0x66u, "Ex 11.4");
    unsigned char uc = 0xFF;
    int nuc = ~uc;
    CHECK(nuc == -256 && nuc != 0, "Ex 11.5: ~0xFF as int is -256");
    int p = 3, q = 3;
    int *pa = &p, *pb = &p;
    *pa ^= *pb; *pb ^= *pa; *pa ^= *pb;            /* XOR swap with aliasing */
    CHECK(p == 0 && q == 3, "Ex 11.6: XOR swap of an object with itself zeroes it");
    /* 11.1.3 */
    CHECK((5u << 3) == 40u && (100u >> 3) == 12u && (0xFFFFFFFFu << 4) == 0xFFFFFFF0u, "Ex 11.7");
    uint8_t one = 1;
    CHECK((one << 8) == 256, "Ex 11.8: uint8_t promoted, 1 << 8 = 256");
    bool fl = true;
    for (int v = -1000; v <= 1000; v++)
        for (unsigned k = 0; k < 8; k++)
            fl &= floor_shr(v, k) == (int)floor(v / (double)(1u << k));
    CHECK(fl && floor_shr(-7, 1) == -4 && floor_shr(INT_MIN, 31) == -1, "Ex 11.9: floor shift");
    /* 11.2.1 */
    unsigned e = 0;
    e = set_bit(e, 0); e = set_bit(e, 4); e = toggle_bit(e, 4); e = toggle_bit(e, 2);
    CHECK(e == 5u, "extra check: 101 = 5");
    CHECK((~1u << 3) == 0xFFFFFFF0u && (~(1u << 3)) == 0xFFFFFFF7u, "Ex 11.10");
    bool asg = true;
    for (unsigned v = 0; v < 256; v++)
        for (unsigned n = 0; n < 8; n++)
            for (unsigned b = 0; b < 2; b++)
                asg &= ((v & ~(1u << n)) | (b << n)) == (b ? set_bit(v, n) : clear_bit(v, n));
    CHECK(asg, "Ex 11.11: branch-free assign_bit");
    CHECK((unsigned char)(0x100u & (1u << 8)) == 0 && (bool)(0x100u & (1u << 8)) && test_bit(0x100u, 8),
          "Ex 11.12: narrowing to unsigned char loses bit 8; bool does not");
    /* 11.2.2 */
    char str[10];
    mode_string(0640, str);
    CHECK(strcmp(str, "rw-r-----") == 0, "Ex 11.13: 0640");
    CHECK(field_get(0x07E0u, 5, 6) == 63u && field_get(0xF800u, 11, 5) == 31u && field_get(0x07E0u, 11, 5) == 0u,
          "Ex 11.14");
    /* 11.2.3 */
    CHECK(bswap16(0xABCDu) == 0xCDABu, "Ex 11.16: bswap16");
    CHECK(rotl32(0x12345678u, 4) == 0x23456781u, "Ex 11.17: rotl 4");
    /* 11.3.1 */
    CHECK((0x57u & 0x58u) == 0x50u && (0x58u | 0x59u) == 0x59u, "Ex 11.19");
    uint64_t bs = 0;
    bs = bs_set(bs, 3); bs = bs_set(bs, 17); bs = bs_set(bs, 40); bs = bs_set(bs, 63);
    CHECK(bs_test(bs, 17) && !bs_test(bs, 18) && popcount_swar64(bs) == 4u, "Ex 11.20: set/test/count");
    CHECK(bs_next_set(bs, 0) == 3 && bs_next_set(bs, 18) == 40 && bs_next_set(bs, 41) == 63 &&
          bs_next_set(bs, 64) == -1 && bs_next_set(bs_set(0, 5), 6) == -1, "Ex 11.20: next_set");
    long t[FEN_N + 1] = { 0 };
    unsigned path[32], len;
    fenwick_prefix(t, 13, path, &len);
    CHECK(len == 3 && path[0] == 13 && path[1] == 12 && path[2] == 8, "Ex 11.21: 13 -> 12 -> 8");
    fenwick_add(t, FEN_N, 5, 0, path, &len);
    CHECK(len == 4 && path[0] == 5 && path[1] == 6 && path[2] == 8 && path[3] == 16, "Ex 11.21: 5 -> 6 -> 8 -> 16");
    /* 11.3.2 */
    CHECK(kernighan_steps(0xAAAAAAAAu) == 16u, "Ex 11.22: 16 steps");
    bool p64 = true;
    for (uint64_t v = 0; v < 65536u; v++) {
        uint64_t ww = v * UINT64_C(0x9E3779B97F4A7C15);
        p64 &= popcount_swar64(ww) == (unsigned)__builtin_popcountll(ww);
    }
    CHECK(p64, "Ex 11.23: 64-bit SWAR");
    CHECK(parity32(0xDEADBEEFu) == 0u && parity32(0x58u) == 1u && parity32(7u) == 1u, "Ex 11.24: parity");
    bool par = true;
    for (uint32_t v = 0; v < 65536u; v++) par &= parity32(v * 0x9E3779B1u) == (popcount_naive(v * 0x9E3779B1u) & 1u);
    CHECK(par, "Ex 11.24: parity = popcount mod 2");
    /* 11.3.3 */
    CHECK(gray_encode(10) == 15u && gray_decode(15) == 10u, "Ex 11.25");
    const unsigned order[8] = { 0, 1, 3, 2, 6, 7, 5, 4 };
    for (unsigned i = 0; i < 8; i++) CHECK(gray_encode(i) == order[i], "Ex 11.27: subset order");
    /* 11.4.1 */
    CHECK(bit_reverse(5, 3) == 5u && bit_reverse(6, 4) == 6u && bit_reverse(3, 5) == 24u, "Ex 11.28");
    bool rc = true;
    for (unsigned bits = 1; bits <= 10; bits++) {
        unsigned n = 1u << bits, r = 0;
        for (unsigned i = 0; i + 1 < n; i++) {
            rc &= r == bit_reverse(i, bits);
            r = rev_increment(r, n);
        }
        rc &= r == bit_reverse(n - 1, bits);
    }
    CHECK(rc, "Ex 11.29: reversed counter");
    unsigned sw = 0;
    for (unsigned i = 0; i < 8; i++) sw += bit_reverse(i, 3) > i;
    CHECK(sw == 2u, "Ex 11.30: N = 8 needs 2 swaps");
    for (unsigned bits = 1; bits <= 12; bits++) {
        unsigned fx = 0, n = 1u << bits;
        for (unsigned i = 0; i < n; i++) fx += bit_reverse(i, bits) == i;
        CHECK(fx == 1u << ((bits + 1) / 2), "Ex 11.30: 2^ceil(b/2) fixed points");
    }
    /* 11.4.2 */
    enum { N8 = 8 };
    double complex xi[N8] = { 0 }, Xi[N8];
    xi[1] = 1;
    dft(xi, Xi, N8);
    bool unit = true;
    for (unsigned k = 0; k < N8; k++) unit &= fabs(cabs(Xi[k]) - 1.0) < 1e-14;
    CHECK(unit, "Ex 11.31: shifted impulse has |X_k| = 1");
    double en = 0;
    for (unsigned k = 0; k < N8; k++) en += creal(Xi[k] * conj(Xi[k]));
    CHECK_CLOSE(en / N8, 1.0, 1e-14, "extra check: Parseval for an impulse, 8/8 = 1");
    CHECK_CLOSE(creal(Xi[2]), 0.0, 1e-14, "Ex 11.31: X_2 = e^{-i pi/2} = -i (real)");
    CHECK_CLOSE(cimag(Xi[2]), -1.0, 1e-14, "Ex 11.31: X_2 = -i (imag)");
    CHECK(1024ul / 2 * 10 == 5120ul && 1024ul * 1024ul == 1048576ul, "Ex 11.32");
    CHECK_CLOSE(1048576.0 / 5120.0, 204.8, 1e-12, "Ex 11.32: ratio 204.8");
    printf("(all exercise answers checked)\n");
}

int main(void)
{
    examples_11_1();
    examples_11_2();
    examples_11_3();
    examples_11_3b();
    examples_11_4();
    exercise_answers();
    return book_finish(11);
}
