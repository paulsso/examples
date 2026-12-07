/* ============================================================================
 * ch09.c - worked examples for Chapter 9 of the book:
 *          Algorithms: Searching and Sorting.
 *
 * Every number quoted in book/09-algorithms.md is printed and checked here.
 * The course's own functions (linear_search, binary_search_int, bubble_sort,
 * selection_sort, insertion_sort, merge_sort, compare_ints_asc/desc) are
 * reached by including main.c. Where the chapter needs to COUNT what an
 * algorithm does (comparisons, swaps, shifts, calls), this file carries an
 * instrumented copy that mirrors the course code line for line, and checks
 * that the copy sorts exactly as the course function does.
 *
 * No undefined behaviour is executed: the overflow of x - y in a bad
 * comparator is computed in a wider type and converted back, which is
 * implementation-defined (GCC: reduction modulo 2^32), never undefined.
 *
 * Build and check (from c-programming/):  make book-check CH=9
 * ========================================================================== */
#include "book_check.h"

#define main course_main
#include "../../main.c"
#undef main

#include <inttypes.h>
#include <stdint.h>

/* ---------------------------------------------------------------------------
 * Deterministic PRNG: xorshift64*, the generator of theory_examples.c.
 * ------------------------------------------------------------------------- */
static uint64_t g_rng = 0x9E3779B97F4A7C15ull;
static uint64_t rng_next(void)
{
    g_rng ^= g_rng >> 12;
    g_rng ^= g_rng << 25;
    g_rng ^= g_rng >> 27;
    return g_rng * 2685821657736338717ull;
}

static bool is_sorted_int(const int *a, size_t n)
{
    for (size_t i = 1; i < n; i++)
        if (a[i - 1] > a[i]) return false;
    return true;
}

static void print_arr(const char *label, const int *a, size_t n)
{
    printf("%s", label);
    print_int_array(a, n);
    printf("\n");
}

static bool next_permutation(int *a, int n)
{
    int i = n - 2;
    while (i >= 0 && a[i] >= a[i + 1]) i--;
    if (i < 0) return false;
    int j = n - 1;
    while (a[j] <= a[i]) j--;
    int t = a[i]; a[i] = a[j]; a[j] = t;
    for (int l = i + 1, r = n - 1; l < r; l++, r--) { t = a[l]; a[l] = a[r]; a[r] = t; }
    return true;
}

static long count_inversions(const int *a, size_t n)
{
    long inv = 0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++) inv += a[i] > a[j];
    return inv;
}

/* ---------------------------------------------------------------------------
 * Instrumented copies of the course algorithms.
 * ------------------------------------------------------------------------- */
typedef struct { long cmp; long moves; long passes; long calls; } Count;

static long linear_search_counted(const int *arr, size_t len, int target, long *cmp)
{
    for (size_t i = 0; i < len; i++) {
        ++*cmp;
        if (arr[i] == target) return (long)i;
    }
    return -1;
}

static long binary_search_counted(const int *arr, size_t len, int target, int *iters)
{
    size_t lo = 0, hi = len;
    *iters = 0;
    while (lo < hi) {
        ++*iters;
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid] == target) return (long)mid;
        if (arr[mid] < target) lo = mid + 1; else hi = mid;
    }
    return -1;
}

static long binary_search_trace(const int *arr, size_t len, int target)
{
    size_t lo = 0, hi = len;
    printf("search %d:\n", target);
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        printf("  lo=%zu hi=%zu mid=%zu arr[mid]=%d", lo, hi, mid, arr[mid]);
        if (arr[mid] == target) { printf("  found\n"); return (long)mid; }
        if (arr[mid] < target) { lo = mid + 1; printf("  go right\n"); }
        else                   { hi = mid;     printf("  go left\n"); }
    }
    printf("  lo=%zu hi=%zu  empty range, not found\n", lo, hi);
    return -1;
}

/* First index i with arr[i] >= target (len if none). */
static size_t lower_bound(const int *arr, size_t len, int target)
{
    size_t lo = 0, hi = len;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid] < target) lo = mid + 1; else hi = mid;
    }
    return lo;
}

/* First index i with arr[i] > target (len if none). */
static size_t upper_bound(const int *arr, size_t len, int target)
{
    size_t lo = 0, hi = len;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid] <= target) lo = mid + 1; else hi = mid;
    }
    return lo;
}

static void bubble_counted(int *arr, size_t len, Count *c)
{
    if (len < 2) return;
    bool swapped = true;
    for (size_t pass = 0; swapped && pass < len - 1; pass++) {
        swapped = false;
        c->passes++;
        for (size_t i = 0; i < len - 1 - pass; i++) {
            c->cmp++;
            if (arr[i] > arr[i + 1]) {
                swap(&arr[i], &arr[i + 1]);
                c->moves++;
                swapped = true;
            }
        }
    }
}

static void selection_counted(int *arr, size_t len, Count *c)
{
    for (size_t i = 0; i + 1 < len; i++) {
        size_t min_index = i;
        for (size_t j = i + 1; j < len; j++) {
            c->cmp++;
            if (arr[j] < arr[min_index]) min_index = j;
        }
        if (min_index != i) {
            swap(&arr[i], &arr[min_index]);
            c->moves++;
        }
    }
}

static void insertion_counted(int *arr, size_t len, Count *c)
{
    for (size_t i = 1; i < len; i++) {
        int key = arr[i];
        size_t j = i;
        while (j > 0 && (c->cmp++, arr[j - 1] > key)) {
            arr[j] = arr[j - 1];
            c->moves++;
            j--;
        }
        arr[j] = key;
    }
}

static void merge_counted(int *arr, int *tmp, size_t lo, size_t mid, size_t hi, Count *c)
{
    size_t i = lo, j = mid, k = lo;
    while (i < mid && j < hi) {
        c->cmp++;
        tmp[k++] = (arr[i] <= arr[j]) ? arr[i++] : arr[j++];
    }
    while (i < mid) tmp[k++] = arr[i++];
    while (j < hi)  tmp[k++] = arr[j++];
    memcpy(arr + lo, tmp + lo, (hi - lo) * sizeof *arr);
    c->moves += (long)(hi - lo);
}

static int g_depth, g_max_depth;

static void msort_counted(int *arr, int *tmp, size_t lo, size_t hi, Count *c)
{
    c->calls++;
    g_depth++;
    if (g_depth > g_max_depth) g_max_depth = g_depth;
    if (hi - lo >= 2) {
        size_t mid = lo + (hi - lo) / 2;
        msort_counted(arr, tmp, lo, mid, c);
        msort_counted(arr, tmp, mid, hi, c);
        merge_counted(arr, tmp, lo, mid, hi, c);
        c->passes++;                       /* number of merges */
    }
    g_depth--;
}

static void merge_sort_counted(int *arr, size_t n, Count *c)
{
    int *tmp = malloc(n * sizeof *tmp);
    if (tmp == NULL) { fprintf(stderr, "out of memory\n"); exit(EXIT_FAILURE); }
    g_depth = g_max_depth = 0;
    msort_counted(arr, tmp, 0, n, c);
    free(tmp);
}

/* Hybrid: insertion sort for ranges of at most `cutoff` elements. */
static void hybrid_range(int *arr, int *tmp, size_t lo, size_t hi, size_t cutoff, Count *c)
{
    c->calls++;
    if (hi - lo <= cutoff) {
        insertion_counted(arr + lo, hi - lo, c);
        return;
    }
    size_t mid = lo + (hi - lo) / 2;
    hybrid_range(arr, tmp, lo, mid, cutoff, c);
    hybrid_range(arr, tmp, mid, hi, cutoff, c);
    merge_counted(arr, tmp, lo, mid, hi, c);
}

/* Worst-case input for top-down merge sort: send even ranks left, odd right. */
static void build_worst(const int *sorted, int *out, size_t n)
{
    if (n < 2) { if (n == 1) out[0] = sorted[0]; return; }
    size_t left = n / 2, right = n - left;
    int *l = malloc(left * sizeof *l), *r = malloc(right * sizeof *r);
    int *sl = malloc(left * sizeof *sl), *sr = malloc(right * sizeof *sr);
    if (!l || !r || !sl || !sr) { fprintf(stderr, "out of memory\n"); exit(EXIT_FAILURE); }
    /* Interleave: the merge must alternate between runs to the very end. */
    size_t li = 0, ri = 0;
    for (size_t k = 0; k < n; k++) {
        if (k % 2 == 0 && ri < right) sr[ri++] = sorted[k];
        else if (li < left)           sl[li++] = sorted[k];
        else                          sr[ri++] = sorted[k];
    }
    build_worst(sl, l, left);
    build_worst(sr, r, right);
    memcpy(out, l, left * sizeof *out);
    memcpy(out + left, r, right * sizeof *out);
    free(l); free(r); free(sl); free(sr);
}

/* Worst-case comparisons of top-down merge sort, closed form. */
static long merge_worst_formula(long n)
{
    if (n <= 1) return 0;
    long c = 0, p = 1;
    while (p < n) { p *= 2; c++; }          /* c = ceil(lg n), p = 2^c */
    return n * c - p + 1;
}

/* ceil(log2(n!)) exactly, with integer arithmetic on n! (n <= 20). */
static int ceil_log2_factorial(int n)
{
    unsigned long long f = 1;
    for (int k = 2; k <= n; k++) f *= (unsigned long long)k;
    int b = 0;
    unsigned long long p = 1;
    while (p < f) { p *= 2; b++; }
    return b;
}

/* Ford-Johnson (merge insertion): sum over k of ceil(log2(3k/4)). */
static int ford_johnson(int n)
{
    int s = 0;
    for (int k = 1; k <= n; k++) {
        int b = 0;
        long p = 1;                         /* smallest b with 2^b >= 3k/4 */
        while (4 * p < 3L * k) { p *= 2; b++; }
        s += b;
    }
    return s;
}

/* ---------------------------------------------------------------------------
 * Records for the stability examples.
 * ------------------------------------------------------------------------- */
typedef struct { int key; int idx; const char *name; } Rec;

static void merge_recs(Rec *a, Rec *tmp, size_t lo, size_t mid, size_t hi, bool use_le)
{
    size_t i = lo, j = mid, k = lo;
    while (i < mid && j < hi) {
        bool take_left = use_le ? (a[i].key <= a[j].key) : (a[i].key < a[j].key);
        tmp[k++] = take_left ? a[i++] : a[j++];
    }
    while (i < mid) tmp[k++] = a[i++];
    while (j < hi)  tmp[k++] = a[j++];
    memcpy(a + lo, tmp + lo, (hi - lo) * sizeof *a);
}

static void msort_recs(Rec *a, Rec *tmp, size_t lo, size_t hi, bool use_le)
{
    if (hi - lo < 2) return;
    size_t mid = lo + (hi - lo) / 2;
    msort_recs(a, tmp, lo, mid, use_le);
    msort_recs(a, tmp, mid, hi, use_le);
    merge_recs(a, tmp, lo, mid, hi, use_le);
}

static int cmp_rec_key_then_idx(const void *pa, const void *pb)
{
    const Rec *a = pa, *b = pb;
    if (a->key != b->key) return (a->key > b->key) - (a->key < b->key);
    return (a->idx > b->idx) - (a->idx < b->idx);
}

static void print_recs(const char *label, const Rec *r, size_t n)
{
    printf("%s", label);
    for (size_t i = 0; i < n; i++) printf(" %s:%d", r[i].name, r[i].key);
    printf("\n");
}

static bool stable_within_keys(const Rec *r, size_t n)
{
    for (size_t i = 1; i < n; i++)
        if (r[i - 1].key == r[i].key && r[i - 1].idx > r[i].idx) return false;
    return true;
}

/* ---------------------------------------------------------------------------
 * Comparators for Section 9.4.
 * ------------------------------------------------------------------------- */
/* What `return x - y;` produces on GCC/x86-64 when it overflows: the true
 * difference reduced modulo 2^32. Computed without signed overflow. */
static int wrapped_sub(int x, int y)
{
    long long d = (long long)x - (long long)y;
    return (int)(int32_t)(uint32_t)(uint64_t)d;   /* implementation-defined */
}

static int compare_by_subtraction(const void *a, const void *b)
{
    return wrapped_sub(*(const int *)a, *(const int *)b);
}

static int sign(int v) { return (v > 0) - (v < 0); }

static int cmp_strings(const void *a, const void *b)
{
    const char *const *x = a;
    const char *const *y = b;
    return strcmp(*x, *y);
}

static int cmp_student_gpa_desc(const void *a, const void *b)
{
    const Student *x = a, *y = b;
    return (x->gpa < y->gpa) - (x->gpa > y->gpa);
}

/* Generic insertion sort over any element type, as qsort would see it. */
static void generic_insertion_sort(void *base, size_t n, size_t size,
                                   int (*cmp)(const void *, const void *))
{
    unsigned char *b = base;
    unsigned char key[64];
    for (size_t i = 1; i < n; i++) {
        memcpy(key, b + i * size, size);
        size_t j = i;
        while (j > 0 && cmp(b + (j - 1) * size, key) > 0) {
            memcpy(b + j * size, b + (j - 1) * size, size);
            j--;
        }
        memcpy(b + j * size, key, size);
    }
}

static long transitivity_violations(const int *v, size_t n, int (*cmp)(const void *, const void *))
{
    long bad = 0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            for (size_t k = 0; k < n; k++)
                if (cmp(&v[i], &v[j]) < 0 && cmp(&v[j], &v[k]) < 0 && !(cmp(&v[i], &v[k]) < 0))
                    bad++;
    return bad;
}

static long antisymmetry_violations(const int *v, size_t n, int (*cmp)(const void *, const void *))
{
    long bad = 0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            if (sign(cmp(&v[i], &v[j])) != -sign(cmp(&v[j], &v[i]))) bad++;
    return bad;
}

static int random_int_full(void) { return (int)(int32_t)(uint32_t)(rng_next() >> 32); }

static long random_triple_test(int (*cmp)(const void *, const void *), long trials, int *wx, int *wy, int *wz)
{
    long bad = 0;
    for (long t = 0; t < trials; t++) {
        int x = random_int_full(), y = random_int_full(), z = random_int_full();
        if (cmp(&x, &y) < 0 && cmp(&y, &z) < 0 && !(cmp(&x, &z) < 0)) {
            if (bad == 0) { *wx = x; *wy = y; *wz = z; }
            bad++;
        }
    }
    return bad;
}

/* ===========================================================================
 * The examples
 * ======================================================================== */

static void ex_9_1(void)
{
    example("9.1", "linear_search on unsorted data");
    int data[] = { 12, 5, 8, 30, 2, 19 };
    size_t len = ARRAY_LEN(data);
    print_arr("data              : ", data, len);
    long a = linear_search(data, len, 30), b = linear_search(data, len, 99);
    long c = linear_search(data, len, 12), d = linear_search(data, len, 19);
    printf("linear_search(30) -> %ld\n", a);
    printf("linear_search(99) -> %ld\n", b);
    printf("linear_search(12) -> %ld   (first element)\n", c);
    printf("linear_search(19) -> %ld   (last element)\n", d);
    int dup[] = { 4, 7, 4, 7 };
    long e = linear_search(dup, ARRAY_LEN(dup), 7);
    printf("in {4, 7, 4, 7}, linear_search(7) -> %ld   (first match wins)\n", e);
    CHECK(a == 3 && b == -1 && c == 0 && d == 5 && e == 1, "linear_search indices");
    CHECK(data[a] == 30, "returned index really holds 30");
}

static void ex_9_2(void)
{
    example("9.2", "counting the comparisons of a linear search");
    enum { N = 1000 };
    int *arr = malloc(N * sizeof *arr);
    if (!arr) { CHECK(false, "malloc"); return; }
    for (int i = 0; i < N; i++) arr[i] = 3 * i + 1;
    long total = 0, worst = 0;
    for (int i = 0; i < N; i++) {
        long cmp = 0;
        long idx = linear_search_counted(arr, N, arr[i], &cmp);
        CHECK(idx == i && idx == linear_search(arr, N, arr[i]), "counted copy agrees");
        total += cmp;
        worst = cmp > worst ? cmp : worst;
    }
    long miss = 0;
    long r = linear_search_counted(arr, N, 0, &miss);
    printf("n = %d, target present at each position in turn:\n", N);
    printf("  mean comparisons %.1f   worst %ld\n", (double)total / N, worst);
    printf("target absent: %ld comparisons, result %ld\n", miss, r);
    CHECK_CLOSE((double)total / N, (N + 1) / 2.0, 1e-12, "mean is (n+1)/2");
    CHECK(worst == N && miss == N && r == -1, "worst and miss cost n");
    free(arr);
}

static void ex_9_3(void)
{
    example("9.3", "demo_searching and a binary search trace");
    demo_searching();
    int s[] = { 2, 5, 8, 12, 19, 30 };
    long f = binary_search_trace(s, ARRAY_LEN(s), 19);
    long g = binary_search_trace(s, ARRAY_LEN(s), 3);
    CHECK(f == 4 && g == -1, "binary search finds 19 at 4, not 3");
    CHECK(f == binary_search_int(s, ARRAY_LEN(s), 19) && g == binary_search_int(s, ARRAY_LEN(s), 3),
          "trace agrees with binary_search_int");
}

static int floor_log2(size_t n) { int b = -1; while (n) { n >>= 1; b++; } return b; }

static void ex_9_4(void)
{
    example("9.4", "the worst case of binary search is floor(log2 n) + 1 probes");
    static const size_t sizes[] = { 1, 2, 3, 7, 8, 1000, 1000000 };
    int *arr = malloc(1000000 * sizeof *arr);
    if (!arr) { CHECK(false, "malloc"); return; }
    printf("        n   worst probes (hit)   worst probes (miss)   floor(log2 n)+1\n");
    for (size_t s = 0; s < ARRAY_LEN(sizes); s++) {
        size_t n = sizes[s];
        for (size_t i = 0; i < n; i++) arr[i] = 2 * (int)i + 1;   /* odd values */
        int worst_hit = 0, worst_miss = 0, it;
        bool ok = true;
        for (size_t i = 0; i < n; i++) {
            long r = binary_search_counted(arr, n, arr[i], &it);
            ok &= (r == (long)i);
            if (it > worst_hit) worst_hit = it;
        }
        for (size_t i = 0; i <= n; i++) {             /* the n+1 gaps */
            long r = binary_search_counted(arr, n, 2 * (int)i, &it);
            ok &= (r == -1);
            if (it > worst_miss) worst_miss = it;
        }
        int predicted = floor_log2(n) + 1;
        printf("%9zu   %18d   %19d   %15d\n", n, worst_hit, worst_miss, predicted);
        CHECK(ok, "binary search correct for n = %zu", n);
        CHECK(worst_hit == predicted && worst_miss == predicted, "worst = floor(lg n)+1 for n = %zu", n);
    }
    free(arr);
}

static void ex_9_5(void)
{
    example("9.5", "the (lo + hi) / 2 overflow");
    int lo = 1500000000, hi = 2000000000;
    long long true_sum = (long long)lo + hi;
    int wrapped = (int)(int32_t)(uint32_t)(uint64_t)true_sum;   /* what the hardware add gives */
    printf("int lo = %d, hi = %d, INT_MAX = %d\n", lo, hi, INT_MAX);
    printf("true lo + hi        = %lld  (does not fit in int)\n", true_sum);
    printf("wrapped to 32 bits  = %d -> mid = %d\n", wrapped, wrapped / 2);
    printf("lo + (hi - lo) / 2  = %d\n", lo + (hi - lo) / 2);
    CHECK(true_sum > INT_MAX && wrapped < 0, "sum exceeds INT_MAX and wraps negative");
    CHECK(lo + (hi - lo) / 2 == 1750000000, "safe midpoint");
    uint32_t ulo = 3000000000u, uhi = 4000000000u;
    uint32_t umid_bad = (ulo + uhi) / 2;               /* defined: wraps mod 2^32 */
    uint32_t umid_ok = ulo + (uhi - ulo) / 2;
    printf("uint32_t lo = %" PRIu32 ", hi = %" PRIu32 ": (lo + hi) / 2 = %" PRIu32 ", lo + (hi - lo) / 2 = %" PRIu32 "\n",
           ulo, uhi, umid_bad, umid_ok);
    CHECK(umid_bad == (uint32_t)((3000000000ull + 4000000000ull) % 4294967296ull / 2), "unsigned wrap");
    CHECK(umid_bad < ulo && umid_ok == 3500000000u, "wrapped mid falls outside [lo, hi)");
}

static void ex_9_6(void)
{
    example("9.6", "bsearch with the course comparator");
    int s[] = { 2, 5, 8, 12, 19, 30 };
    int key = 19, absent = 3;
    int *p = bsearch(&key, s, ARRAY_LEN(s), sizeof s[0], compare_ints_asc);
    int *q = bsearch(&absent, s, ARRAY_LEN(s), sizeof s[0], compare_ints_asc);
    printf("bsearch(19) -> element %td, value %d\n", p - s, *p);
    printf("bsearch(3)  -> %s\n", q == NULL ? "NULL" : "non-NULL");
    CHECK(p != NULL && p - s == 4 && *p == 19 && q == NULL, "bsearch results");
}

static void ex_9_7(void)
{
    example("9.7", "duplicates: lower_bound and upper_bound");
    int a[] = { 1, 2, 2, 2, 3, 5, 5, 8 };
    size_t n = ARRAY_LEN(a);
    print_arr("a                    : ", a, n);
    long any = binary_search_int(a, n, 2);
    size_t lb = lower_bound(a, n, 2), ub = upper_bound(a, n, 2);
    printf("binary_search_int(2) -> %ld\n", any);
    printf("lower_bound(2) = %zu, upper_bound(2) = %zu, count = %zu\n", lb, ub, ub - lb);
    size_t ins = lower_bound(a, n, 4), end = lower_bound(a, n, 9);
    printf("lower_bound(4) = %zu   (where 4 would be inserted)\n", ins);
    printf("lower_bound(9) = %zu   (past the end)\n", end);
    CHECK(any == 2 && lb == 1 && ub == 4 && ins == 5 && end == 8, "bounds");
    size_t c2 = 0;
    for (size_t i = 0; i < n; i++) c2 += a[i] == 2;
    CHECK(c2 == ub - lb, "count of 2s by scanning");
}

static const int DEMO[] = { 42, 7, 19, 3, 88, 27, 1, 65 };
#define DEMO_N ARRAY_LEN(DEMO)

static void ex_9_8(void)
{
    example("9.8", "demo_sorting");
    demo_sorting();
    int ref[DEMO_N];
    memcpy(ref, DEMO, sizeof ref);
    qsort(ref, DEMO_N, sizeof ref[0], compare_ints_asc);
    int w[DEMO_N];
    void (*sorts[])(int *, size_t) = { bubble_sort, selection_sort, insertion_sort };
    bool ok = true;
    for (size_t s = 0; s < ARRAY_LEN(sorts); s++) {
        memcpy(w, DEMO, sizeof w);
        sorts[s](w, DEMO_N);
        ok &= memcmp(w, ref, sizeof w) == 0;
    }
    memcpy(w, DEMO, sizeof w);
    ok &= merge_sort(w, DEMO_N) && memcmp(w, ref, sizeof w) == 0;
    CHECK(ok && ref[0] == 1 && ref[7] == 88, "all course sorts agree with qsort");
}

static void ex_9_9(void)
{
    example("9.9", "bubble sort passes, comparisons and swaps");
    int w[DEMO_N];
    const char *names[] = { "demo", "sorted", "reversed" };
    printf("input       passes  comparisons  swaps  inversions\n");
    for (int t = 0; t < 3; t++) {
        memcpy(w, DEMO, sizeof w);
        if (t >= 1) insertion_sort(w, DEMO_N);
        if (t == 2) array_reverse(w, DEMO_N);
        long inv = count_inversions(w, DEMO_N);
        int course[DEMO_N];
        memcpy(course, w, sizeof w);
        bubble_sort(course, DEMO_N);
        Count c = { 0, 0, 0, 0 };
        bubble_counted(w, DEMO_N, &c);
        printf("%-10s  %6ld  %11ld  %5ld  %10ld\n", names[t], c.passes, c.cmp, c.moves, inv);
        CHECK(memcmp(course, w, sizeof w) == 0, "counted bubble matches course bubble_sort");
        CHECK(c.moves == inv, "bubble swaps equal inversions (%s)", names[t]);
        if (t == 0) CHECK(c.passes == 7 && c.cmp == 28 && inv == 14, "demo numbers");
        if (t == 1) CHECK(c.passes == 1 && c.cmp == 7 && inv == 0, "sorted: one pass, n-1 comparisons");
        if (t == 2) CHECK(c.passes == 7 && c.cmp == 28 && inv == 28, "reversed: n(n-1)/2");
    }
}

static void ex_9_10(void)
{
    example("9.10", "selection sort: always n(n-1)/2 comparisons, at most n-1 swaps");
    enum { N = 100 };
    int a[N], b[N];
    printf("n = %d      selection: comparisons  swaps   bubble: comparisons  swaps\n", N);
    for (int t = 0; t < 3; t++) {
        for (int i = 0; i < N; i++) a[i] = t == 0 ? i : t == 1 ? N - i : (int)(rng_next() % 1000);
        memcpy(b, a, sizeof a);
        Count s = { 0, 0, 0, 0 }, bb = { 0, 0, 0, 0 };
        int course[N];
        memcpy(course, a, sizeof a);
        selection_sort(course, N);
        selection_counted(a, N, &s);
        bubble_counted(b, N, &bb);
        const char *nm = t == 0 ? "sorted" : t == 1 ? "reversed" : "random";
        printf("%-9s %22ld  %5ld   %19ld  %5ld\n", nm, s.cmp, s.moves, bb.cmp, bb.moves);
        CHECK(memcmp(course, a, sizeof a) == 0 && memcmp(a, b, sizeof a) == 0, "selection copy agrees");
        CHECK(s.cmp == N * (N - 1) / 2 && s.moves <= N - 1, "selection bound (%s)", nm);
        if (t == 0) CHECK(s.moves == 0 && bb.moves == 0 && bb.cmp == N - 1, "sorted");
        if (t == 1) CHECK(s.moves == 50 && bb.moves == 4950 && bb.cmp == 4950, "reversed");
    }
}

static void ex_9_11(void)
{
    example("9.11", "insertion sort, one step at a time");
    int w[DEMO_N];
    memcpy(w, DEMO, sizeof w);
    print_arr("start        : ", w, DEMO_N);
    long total = 0;
    for (size_t i = 1; i < DEMO_N; i++) {
        int key = w[i];
        size_t j = i;
        long shifts = 0;
        while (j > 0 && w[j - 1] > key) { w[j] = w[j - 1]; j--; shifts++; }
        w[j] = key;
        total += shifts;
        printf("insert %2d -> ", key);
        print_int_array(w, DEMO_N);
        printf("  (%ld shift%s)\n", shifts, shifts == 1 ? "" : "s");
    }
    printf("total shifts : %ld\n", total);
    int course[DEMO_N];
    memcpy(course, DEMO, sizeof course);
    insertion_sort(course, DEMO_N);
    CHECK(memcmp(course, w, sizeof w) == 0, "trace matches insertion_sort");
    CHECK(total == 14 && total == count_inversions(DEMO, DEMO_N), "14 shifts = 14 inversions");
}

static void ex_9_12(void)
{
    example("9.12", "100 random values: inversions equal shifts");
    /* The state theory_examples.c's generator has reached when its Chapter 9
     * example starts, so these are the same 100 values. */
    uint64_t saved = g_rng;
    g_rng = 0xC35D4A3D84540539ull;
    int a[100], b[100];
    for (int i = 0; i < 100; i++) a[i] = (int)(rng_next() % 1000);
    g_rng = saved;
    long inv = count_inversions(a, 100);
    memcpy(b, a, sizeof b);
    Count c = { 0, 0, 0, 0 };
    insertion_counted(b, 100, &c);
    insertion_sort(a, 100);
    long ties = 0;
    for (int i = 0; i < 100; i++) for (int j = i + 1; j < 100; j++) ties += a[i] == a[j];
    double mean = 100.0 * 99.0 / 4.0;
    double sd = sqrt(100.0 * 99.0 * 205.0 / 72.0);
    printf("inversions %ld, insertion-sort shifts %ld\n", inv, c.moves);
    printf("expected n(n-1)/4 = %.0f, standard deviation %.1f, z = %.2f\n",
           mean, sd, ((double)inv - mean) / sd);
    printf("tied pairs among the 100 values: %ld\n", ties);
    CHECK(inv == 2563 && c.moves == inv && memcmp(a, b, sizeof a) == 0, "2563 = 2563");
    CHECK_CLOSE(mean, 2475.0, 1e-12, "n(n-1)/4");
    CHECK_CLOSE(sd, 167.9, 1e-3, "sd ~ 168");
}

static void ex_9_13(void)
{
    example("9.13", "nearly sorted input: Theta(n + I)");
    enum { N = 1000 };
    static int a[N], b[N];
    for (int i = 0; i < N; i++) a[i] = i;
    for (int k = 0; k < 10; k++) { int p = 100 * k + 50; int t = a[p]; a[p] = a[p + 1]; a[p + 1] = t; }
    memcpy(b, a, sizeof a);
    Count near = { 0, 0, 0, 0 }, rev = { 0, 0, 0, 0 };
    long inv_near = count_inversions(a, N);
    insertion_counted(a, N, &near);
    for (int i = 0; i < N; i++) b[i] = N - i;
    long inv_rev = count_inversions(b, N);
    insertion_counted(b, N, &rev);
    printf("n = %d          inversions  shifts  comparisons\n", N);
    printf("10 swapped pairs %10ld  %6ld  %11ld\n", inv_near, near.moves, near.cmp);
    printf("reversed         %10ld  %6ld  %11ld\n", inv_rev, rev.moves, rev.cmp);
    CHECK(inv_near == 10 && near.moves == 10 && near.cmp == 1009, "nearly sorted: n - 1 + I");
    CHECK(inv_rev == 499500 && rev.moves == 499500 && rev.cmp == 499500, "reversed: n(n-1)/2");
    CHECK(is_sorted_int(a, N) && is_sorted_int(b, N), "both sorted");
}

static void ex_9_14(void)
{
    example("9.14", "four sorts, three inputs, n = 100");
    enum { N = 100 };
    int in[3][N];
    for (int i = 0; i < N; i++) { in[0][i] = i; in[1][i] = N - i; }
    uint64_t saved = g_rng;
    g_rng = 0xC35D4A3D84540539ull;                   /* the 100 values of Example 9.12 */
    for (int i = 0; i < N; i++) in[2][i] = (int)(rng_next() % 1000);
    g_rng = saved;
    const char *nm[3] = { "sorted", "reversed", "random" };
    printf("comparisons / writes   %-14s %-14s %s\n", nm[0], nm[1], nm[2]);
    const char *alg[4] = { "bubble (swaps)", "selection (swaps)", "insertion (shifts)", "merge (copies)" };
    long table[4][3][2];
    for (int a = 0; a < 4; a++) {
        printf("%-22s", alg[a]);
        for (int t = 0; t < 3; t++) {
            int w[N];
            memcpy(w, in[t], sizeof w);
            Count c = { 0, 0, 0, 0 };
            if (a == 0) bubble_counted(w, N, &c);
            else if (a == 1) selection_counted(w, N, &c);
            else if (a == 2) insertion_counted(w, N, &c);
            else merge_sort_counted(w, N, &c);
            CHECK(is_sorted_int(w, N), "%s sorts %s", alg[a], nm[t]);
            table[a][t][0] = c.cmp;
            table[a][t][1] = c.moves;
            char cell[32];
            snprintf(cell, sizeof cell, "%ld / %ld", c.cmp, c.moves);
            printf(t < 2 ? " %-14s" : " %s", cell);
        }
        printf("\n");
    }
    CHECK(table[0][2][1] == 2563 && table[2][2][1] == 2563, "bubble swaps = insertion shifts = I");
    CHECK(table[1][0][0] == 4950 && table[1][1][0] == 4950 && table[1][2][0] == 4950, "selection always 4950");
    CHECK(table[2][0][0] == 99 && table[0][0][0] == 99, "sorted input: n - 1");
    CHECK(table[3][0][0] == 316 && table[3][1][0] == 356, "merge on sorted / reversed");
    CHECK(table[3][0][1] == 672 && table[3][2][1] == 672, "merge copies n per level");
}

static void ex_9_15(void)
{
    example("9.15", "inversions over all 40320 permutations of 8");
    int p[8] = { 0, 1, 2, 3, 4, 5, 6, 7 };
    long count = 0, sum = 0, sumsq = 0, maxinv = 0, zero = 0;
    do {
        long inv = count_inversions(p, 8);
        count++; sum += inv; sumsq += inv * inv;
        if (inv > maxinv) maxinv = inv;
        zero += inv == 0;
    } while (next_permutation(p, 8));
    double mean = (double)sum / (double)count;
    double var = (double)sumsq / (double)count - mean * mean;
    printf("permutations %ld, mean inversions %.3f, variance %.3f, max %ld, sorted ones %ld\n",
           count, mean, var, maxinv, zero);
    printf("formulas: n(n-1)/4 = %.3f, n(n-1)(2n+5)/72 = %.3f, n(n-1)/2 = %d\n",
           8.0 * 7 / 4, 8.0 * 7 * 21 / 72, 8 * 7 / 2);
    CHECK(count == 40320 && maxinv == 28 && zero == 1, "count, max, one sorted");
    CHECK_CLOSE(mean, 14.0, 1e-12, "mean n(n-1)/4");
    CHECK_CLOSE(var, 8.0 * 7 * 21 / 72, 1e-9, "variance n(n-1)(2n+5)/72");
}

static void ex_9_16(void)
{
    example("9.16", "merging two sorted runs");
    int arr[8] = { 3, 7, 19, 42, 1, 27, 65, 88 }, tmp[8];
    size_t i = 0, j = 4, k = 0;
    int cmp = 0;
    while (i < 4 && j < 8) {
        cmp++;
        bool left = arr[i] <= arr[j];
        printf("compare %2d <= %2d ? %-3s -> take %2d\n", arr[i], arr[j], left ? "yes" : "no",
               left ? arr[i] : arr[j]);
        tmp[k++] = left ? arr[i++] : arr[j++];
    }
    printf("left run %s; copy the rest:", i == 4 ? "exhausted" : "remains");
    while (i < 4) { printf(" %d", arr[i]); tmp[k++] = arr[i++]; }
    while (j < 8) { printf(" %d", arr[j]); tmp[k++] = arr[j++]; }
    printf("\n");
    print_arr("merged: ", tmp, 8);
    printf("comparisons: %d (at most %d = m + n - 1)\n", cmp, 7);
    int course[8] = { 3, 7, 19, 42, 1, 27, 65, 88 }, ct[8];
    merge(course, ct, 0, 4, 8);
    CHECK(memcmp(course, tmp, sizeof tmp) == 0, "course merge() agrees");
    CHECK(cmp == 6, "6 comparisons");
}

static void ex_9_17(void)
{
    example("9.17", "the shape of the recursion");
    static const size_t sizes[] = { 8, 1000 };
    printf("    n   range calls   merges   max depth   buffer bytes\n");
    for (size_t s = 0; s < 2; s++) {
        size_t n = sizes[s];
        int *a = malloc(n * sizeof *a), *b = malloc(n * sizeof *b);
        if (!a || !b) { free(a); free(b); CHECK(false, "malloc"); return; }
        for (size_t i = 0; i < n; i++) a[i] = (int)(rng_next() % 1000);
        memcpy(b, a, n * sizeof *a);
        Count c = { 0, 0, 0, 0 };
        merge_sort_counted(a, n, &c);
        bool ok = merge_sort(b, n);
        printf("%5zu   %11ld   %6ld   %9d   %12zu\n", n, c.calls, c.passes, g_max_depth, n * sizeof(int));
        CHECK(ok && memcmp(a, b, n * sizeof *a) == 0, "counted copy matches merge_sort");
        CHECK(c.calls == (long)(2 * n - 1) && c.passes == (long)(n - 1), "2n-1 calls, n-1 merges");
        int levels = 0;
        while (((size_t)1 << levels) < n) levels++;
        CHECK(g_max_depth == levels + 1, "depth = ceil(lg n) + 1");
        free(a); free(b);
    }
}

static void ex_9_18(void)
{
    example("9.18", "merge sort comparisons for n = 1024");
    enum { N = 1024 };
    int *sorted = malloc(N * sizeof *sorted), *w = malloc(N * sizeof *w);
    if (!sorted || !w) { free(sorted); free(w); CHECK(false, "malloc"); return; }
    for (int i = 0; i < N; i++) sorted[i] = i;
    Count cs = { 0, 0, 0, 0 }, cw = { 0, 0, 0, 0 }, cr = { 0, 0, 0, 0 };
    memcpy(w, sorted, N * sizeof *w);
    merge_sort_counted(w, N, &cs);
    build_worst(sorted, w, N);
    merge_sort_counted(w, N, &cw);
    CHECK(memcmp(w, sorted, N * sizeof *w) == 0, "worst input sorts");
    for (int i = 0; i < N; i++) w[i] = i;
    for (int i = N - 1; i > 0; i--) { int j = (int)(rng_next() % (uint64_t)(i + 1)); int t = w[i]; w[i] = w[j]; w[j] = t; }
    merge_sort_counted(w, N, &cr);
    double expect = 10.0 * N;
    double sigma = 0;
    for (int j = 0; j < 10; j++) sigma += 1.0 / ((double)(1 << j) + 1.0);
    expect -= N * sigma;
    printf("sorted input       %5ld   (n/2) lg n          = %d\n", cs.cmp, N / 2 * 10);
    printf("worst-case input   %5ld   n lg n - n + 1      = %ld\n", cw.cmp, merge_worst_formula(N));
    printf("random permutation %5ld   expected value      = %.1f\n", cr.cmp, expect);
    printf("n lg n = %d\n", N * 10);
    CHECK(cs.cmp == 5120 && cw.cmp == 9217 && merge_worst_formula(N) == 9217, "best and worst");
    CHECK(fabs((double)cr.cmp - expect) < 40.0, "random close to expectation");
    CHECK_CLOSE(expect, 8947.15, 1e-5, "expected comparisons");
    free(sorted); free(w);
}

static Rec RECS[] = {
    { 85, 0, "Ana" }, { 72, 1, "Ben" }, { 85, 2, "Cai" }, { 90, 3, "Dee" },
    { 72, 4, "Eli" }, { 85, 5, "Fay" }, { 60, 6, "Gus" }, { 72, 7, "Hal" },
};
#define RECS_N ARRAY_LEN(RECS)

static void ex_9_19(void)
{
    example("9.19", "a stable sort keeps ties in input order");
    Rec r[RECS_N], tmp[RECS_N];
    memcpy(r, RECS, sizeof r);
    print_recs("input        :", r, RECS_N);
    msort_recs(r, tmp, 0, RECS_N, true);
    print_recs("merge (<=)   :", r, RECS_N);
    CHECK(stable_within_keys(r, RECS_N), "stable with <=");
    CHECK(strcmp(r[1].name, "Ben") == 0 && strcmp(r[2].name, "Eli") == 0 && strcmp(r[3].name, "Hal") == 0,
          "72s in order Ben Eli Hal");
}

static void ex_9_20(void)
{
    example("9.20", "the same merge with < instead of <=");
    Rec r[RECS_N], tmp[RECS_N];
    memcpy(r, RECS, sizeof r);
    msort_recs(r, tmp, 0, RECS_N, false);
    print_recs("merge (<)    :", r, RECS_N);
    bool sorted = true;
    for (size_t i = 1; i < RECS_N; i++) sorted &= r[i - 1].key <= r[i].key;
    printf("sorted by key: %s, ties in input order: %s\n", sorted ? "yes" : "no",
           stable_within_keys(r, RECS_N) ? "yes" : "no");
    CHECK(sorted && !stable_within_keys(r, RECS_N), "sorted but unstable");
}

static void ex_9_21(void)
{
    example("9.21", "making qsort stable with a tie-breaking key");
    Rec q[RECS_N], m[RECS_N], tmp[RECS_N];
    memcpy(q, RECS, sizeof q);
    memcpy(m, RECS, sizeof m);
    qsort(q, RECS_N, sizeof q[0], cmp_rec_key_then_idx);
    msort_recs(m, tmp, 0, RECS_N, true);
    print_recs("qsort (key,idx):", q, RECS_N);
    bool same = true;
    for (size_t i = 0; i < RECS_N; i++) same &= q[i].idx == m[i].idx;
    printf("identical to the stable merge sort: %s\n", same ? "yes" : "no");
    printf("sizeof(Rec) = %zu bytes\n", sizeof(Rec));
    CHECK(same && stable_within_keys(q, RECS_N), "tie-break makes the result unique");
    CHECK(sizeof(Rec) == 16, "LP64: two ints + pointer");
}

static void ex_9_22(void)
{
    example("9.22", "a decision tree for n = 3");
    int p[3] = { 1, 2, 3 };
    int ins_worst = 0, ins_total = 0, mer_worst = 0, mer_total = 0, perms = 0;
    printf("input    insertion  merge\n");
    do {
        int a[3], b[3];
        memcpy(a, p, sizeof a);
        memcpy(b, p, sizeof b);
        Count ci = { 0, 0, 0, 0 }, cm = { 0, 0, 0, 0 };
        insertion_counted(a, 3, &ci);
        merge_sort_counted(b, 3, &cm);
        printf("%d %d %d  %9ld  %5ld\n", p[0], p[1], p[2], ci.cmp, cm.cmp);
        ins_total += (int)ci.cmp; mer_total += (int)cm.cmp; perms++;
        if (ci.cmp > ins_worst) ins_worst = (int)ci.cmp;
        if (cm.cmp > mer_worst) mer_worst = (int)cm.cmp;
    } while (next_permutation(p, 3));
    printf("leaves 3! = %d, ceil(log2 6) = %d\n", perms, ceil_log2_factorial(3));
    printf("worst: insertion %d, merge %d; total: insertion %d, merge %d\n",
           ins_worst, mer_worst, ins_total, mer_total);
    CHECK(perms == 6 && ceil_log2_factorial(3) == 3 && ins_worst == 3 && mer_worst == 3, "n = 3");
    CHECK(ins_total == 16 && mer_total == 16, "both average 16/6 = 2.667");
}

static void ex_9_23(void)
{
    example("9.23", "merge sort on all 40320 permutations of 8");
    int perm[8] = { 0, 1, 2, 3, 4, 5, 6, 7 }, work[8];
    long worst = 0, total = 0, count = 0, at_worst = 0;
    bool agree = true;
    do {
        memcpy(work, perm, sizeof work);
        Count c = { 0, 0, 0, 0 };
        merge_sort_counted(work, 8, &c);
        if (c.cmp > worst) { worst = c.cmp; at_worst = 0; }
        if (c.cmp == worst) at_worst++;
        total += c.cmp;
        count++;
        int course[8];
        memcpy(course, perm, sizeof course);
        agree &= merge_sort(course, 8) && memcmp(course, work, sizeof work) == 0;
    } while (next_permutation(perm, 8));
    printf("permutations %ld: worst %ld, mean %.3f comparisons\n", count, worst, (double)total / (double)count);
    printf("permutations that need the worst case: %ld\n", at_worst);
    printf("information bound ceil(log2 8!) = %d; n lg n - n + 1 = %ld\n",
           ceil_log2_factorial(8), merge_worst_formula(8));
    printf("course merge_sort agrees on every permutation: %s\n", agree ? "yes" : "no");
    CHECK(count == 40320 && worst == 17 && agree, "worst 17, course agrees");
    CHECK_CLOSE((double)total / (double)count, 15.733, 5e-4 / 15.733, "mean 15.733");
    CHECK(ceil_log2_factorial(8) == 16 && (int)ceil(log2(40320.0)) == 16, "bound 16");
}

static void ex_9_24(void)
{
    example("9.24", "lower bound, merge sort and merge insertion, n = 1..12");
    printf(" n  ceil(lg n!)  n lg n - 1.443n  merge worst  merge-insertion\n");
    for (int n = 1; n <= 12; n++) {
        long measured = -1;
        if (n <= 9) {
            int p[9], w[9];
            for (int i = 0; i < n; i++) p[i] = i;
            measured = 0;
            do {
                memcpy(w, p, (size_t)n * sizeof *w);
                Count c = { 0, 0, 0, 0 };
                merge_sort_counted(w, (size_t)n, &c);
                if (c.cmp > measured) measured = c.cmp;
            } while (next_permutation(p, n));
            CHECK(measured == merge_worst_formula(n), "exhaustive worst = formula for n = %d", n);
        }
        double approx = n * log2((double)n) - 1.443 * n;
        printf("%2d  %11d  %15.1f  %11ld  %15d\n", n, ceil_log2_factorial(n), approx,
               merge_worst_formula(n), ford_johnson(n));
        CHECK(ceil_log2_factorial(n) == (int)ceil(lgamma(n + 1.0) / log(2.0) - 1e-9), "bound via lgamma, n = %d", n);
        CHECK(ford_johnson(n) >= ceil_log2_factorial(n), "FJ above bound");
        if (n <= 11) CHECK(ford_johnson(n) == ceil_log2_factorial(n), "FJ meets bound for n = %d", n);
    }
    CHECK(ford_johnson(8) == 16 && ford_johnson(12) == 30 && ceil_log2_factorial(12) == 29, "n = 8, 12");
}

static void ex_9_25(void)
{
    example("9.25", "qsort both ways with the course comparators");
    int w[DEMO_N];
    memcpy(w, DEMO, sizeof w);
    qsort(w, DEMO_N, sizeof w[0], compare_ints_asc);
    print_arr("qsort (asc)  : ", w, DEMO_N);
    CHECK(is_sorted_int(w, DEMO_N), "ascending");
    qsort(w, DEMO_N, sizeof w[0], compare_ints_desc);
    print_arr("qsort (desc) : ", w, DEMO_N);
    CHECK(w[0] == 88 && w[DEMO_N - 1] == 1, "descending");
    int x = 5, y = 9;
    printf("compare_ints_asc(5, 9) = %d, compare_ints_desc(5, 9) = %d\n",
           compare_ints_asc(&x, &y), compare_ints_desc(&x, &y));
    CHECK(compare_ints_asc(&x, &y) == -1 && compare_ints_desc(&x, &y) == 1, "-1 and +1");
}

static void ex_9_26(void)
{
    example("9.26", "sorting strings and structs");
    const char *names[] = { "dijkstra", "hoare", "knuth", "bentley", "floyd" };
    size_t n = ARRAY_LEN(names);
    qsort(names, n, sizeof names[0], cmp_strings);
    printf("names :");
    for (size_t i = 0; i < n; i++) printf(" %s", names[i]);
    printf("\n");
    CHECK(strcmp(names[0], "bentley") == 0 && strcmp(names[4], "knuth") == 0, "names sorted");
    Student s[] = { { "Alice", 1001, 3.8 }, { "Bob", 1002, 3.1 }, { "Chen", 1003, 3.95 }, { "Dana", 1004, 3.5 } };
    qsort(s, ARRAY_LEN(s), sizeof s[0], cmp_student_gpa_desc);
    for (size_t i = 0; i < ARRAY_LEN(s); i++) student_print(&s[i]);
    printf("sizeof(Student) = %zu, qsort moves that many bytes per element\n", sizeof(Student));
    CHECK(s[0].id == 1003 && s[3].id == 1002, "by gpa descending");
    CHECK(sizeof(Student) == 48 && offsetof(Student, gpa) == 40, "LP64 layout: 32 + 4 + 4 pad + 8");
}

static void ex_9_27(void)
{
    example("9.27", "checking the comparator contract on extreme values");
    const int v[] = { INT_MIN, INT_MIN + 1, -1, 0, 1, INT_MAX - 1, INT_MAX };
    size_t n = ARRAY_LEN(v);
    long a1 = antisymmetry_violations(v, n, compare_ints_asc);
    long t1 = transitivity_violations(v, n, compare_ints_asc);
    long a2 = antisymmetry_violations(v, n, compare_by_subtraction);
    long t2 = transitivity_violations(v, n, compare_by_subtraction);
    printf("%zu values, %zu ordered pairs, %zu triples\n", n, n * n, n * n * n);
    printf("compare_ints_asc  : antisymmetry violations %2ld, transitivity violations %2ld\n", a1, t1);
    printf("x - y (wrapping)  : antisymmetry violations %2ld, transitivity violations %2ld\n", a2, t2);
    CHECK(a1 == 0 && t1 == 0, "course comparator is a strict weak ordering");
    CHECK(a2 > 0 && t2 > 0, "subtraction comparator is not");
}

static void ex_9_28(void)
{
    example("9.28", "why x - y is wrong");
    long long diff = (long long)INT_MIN - 1;
    int as_int = (int)(int32_t)(uint32_t)(uint64_t)diff;
    printf("INT_MIN - 1 = %lld; reduced to 32 bits = %d (positive!)\n", diff, as_int);
    int x = INT_MIN, y = 1;
    printf("compare_ints_asc(INT_MIN, 1) = %d\n", compare_ints_asc(&x, &y));
    CHECK(diff == -2147483649LL && as_int == 2147483647 && compare_ints_asc(&x, &y) < 0, "INT_MIN - 1");
    int a = INT_MIN, b = 0, c = INT_MAX;
    printf("x - y says: INT_MIN < 0 (%d), 0 < INT_MAX (%d), INT_MAX < INT_MIN (%d)\n",
           wrapped_sub(a, b), wrapped_sub(b, c), wrapped_sub(c, a));
    CHECK(wrapped_sub(a, b) < 0 && wrapped_sub(b, c) < 0 && wrapped_sub(c, a) < 0, "a cycle");
    CHECK(wrapped_sub(c, a) == -1 && wrapped_sub(b, c) == -INT_MAX, "values");
}

static void ex_9_29(void)
{
    example("9.29", "finding a bad comparator with random triples");
    uint64_t saved = g_rng;
    g_rng = 2024;
    int wx = 0, wy = 0, wz = 0;
    long bad_sub = random_triple_test(compare_by_subtraction, 100000, &wx, &wy, &wz);
    int ox = 0, oy = 0, oz = 0;
    long bad_course = random_triple_test(compare_ints_asc, 100000, &ox, &oy, &oz);
    g_rng = saved;
    printf("100000 random triples: x - y fails %ld times, compare_ints_asc %ld times\n", bad_sub, bad_course);
    printf("first failing triple: x = %d, y = %d, z = %d\n", wx, wy, wz);
    CHECK(bad_sub > 0 && bad_course == 0, "tester separates the two comparators");
    CHECK(compare_by_subtraction(&wx, &wy) < 0 && compare_by_subtraction(&wy, &wz) < 0 &&
          !(compare_by_subtraction(&wx, &wz) < 0), "the reported triple is a real violation");
    int v[] = { 0, INT_MAX, INT_MIN, 1, -1 };
    generic_insertion_sort(v, ARRAY_LEN(v), sizeof v[0], compare_by_subtraction);
    printf("insertion sort with x - y: %d %d %d %d %d\n", v[0], v[1], v[2], v[3], v[4]);
    CHECK(!is_sorted_int(v, ARRAY_LEN(v)), "bad comparator gives unsorted output");
    generic_insertion_sort(v, ARRAY_LEN(v), sizeof v[0], compare_ints_asc);
    printf("insertion sort with compare_ints_asc: %d %d %d %d %d\n", v[0], v[1], v[2], v[3], v[4]);
    CHECK(is_sorted_int(v, ARRAY_LEN(v)), "course comparator sorts");
}

static void ex_9_30(void)
{
    example("9.30", "a hybrid merge sort with an insertion-sort cutoff");
    enum { N = 1024 };
    int *orig = malloc(N * sizeof *orig), *w = malloc(N * sizeof *w), *tmp = malloc(N * sizeof *tmp);
    if (!orig || !w || !tmp) { free(orig); free(w); free(tmp); CHECK(false, "malloc"); return; }
    for (int i = 0; i < N; i++) orig[i] = (int)(rng_next() % 100000);
    printf("cutoff   range calls   comparisons   element writes\n");
    static const size_t cutoffs[] = { 1, 8, 16, 32 };
    long calls[4];
    for (size_t c = 0; c < 4; c++) {
        memcpy(w, orig, N * sizeof *w);
        Count k = { 0, 0, 0, 0 };
        hybrid_range(w, tmp, 0, N, cutoffs[c], &k);
        calls[c] = k.calls;
        printf("%6zu   %11ld   %11ld   %14ld\n", cutoffs[c], k.calls, k.cmp, k.moves);
        CHECK(is_sorted_int(w, N), "hybrid sorts with cutoff %zu", cutoffs[c]);
    }
    CHECK(calls[0] == 2 * N - 1 && calls[1] == 255 && calls[2] == 127 && calls[3] == 63, "2N/c - 1 calls");
    free(orig); free(w); free(tmp);
}

static void ex_9_31(void)
{
    example("9.31", "every course sort against qsort on 2000 values with duplicates");
    enum { N = 2000 };
    int *orig = malloc(N * sizeof *orig), *ref = malloc(N * sizeof *ref), *w = malloc(N * sizeof *w);
    if (!orig || !ref || !w) { free(orig); free(ref); free(w); CHECK(false, "malloc"); return; }
    for (int i = 0; i < N; i++) orig[i] = (int)(rng_next() % 50) - 25;
    memcpy(ref, orig, N * sizeof *ref);
    qsort(ref, N, sizeof *ref, compare_ints_asc);
    const char *names[] = { "bubble_sort", "selection_sort", "insertion_sort", "merge_sort" };
    int pass = 0;
    for (int s = 0; s < 4; s++) {
        memcpy(w, orig, N * sizeof *w);
        if (s == 0) bubble_sort(w, N);
        else if (s == 1) selection_sort(w, N);
        else if (s == 2) insertion_sort(w, N);
        else if (!merge_sort(w, N)) { CHECK(false, "merge_sort out of memory"); continue; }
        bool same = memcmp(w, ref, N * sizeof *w) == 0;
        pass += same;
        printf("%-15s %s\n", names[s], same ? "matches qsort" : "DIFFERS");
    }
    long sum_o = 0, sum_r = 0;
    for (int i = 0; i < N; i++) { sum_o += orig[i]; sum_r += ref[i]; }
    printf("%d of 4 agree; distinct values 50, min %d, max %d\n", pass, ref[0], ref[N - 1]);
    CHECK(pass == 4 && sum_o == sum_r && ref[0] == -25 && ref[N - 1] == 24, "all agree");
    long found = 0;
    for (int v = -25; v < 25; v++) found += binary_search_int(ref, N, v) >= 0;
    CHECK(found == 50, "every value findable by binary search");
    free(orig); free(ref); free(w);
}

/* ---------------------------------------------------------------------------
 * Exercise answers (not quoted in the chapter).
 * ------------------------------------------------------------------------- */
static long merge_count_inv(int *a, int *tmp, size_t lo, size_t hi)
{
    if (hi - lo < 2) return 0;
    size_t mid = lo + (hi - lo) / 2;
    long inv = merge_count_inv(a, tmp, lo, mid) + merge_count_inv(a, tmp, mid, hi);
    size_t i = lo, j = mid, k = lo;
    while (i < mid && j < hi) {
        if (a[i] <= a[j]) tmp[k++] = a[i++];
        else { inv += (long)(mid - i); tmp[k++] = a[j++]; }
    }
    while (i < mid) tmp[k++] = a[i++];
    while (j < hi)  tmp[k++] = a[j++];
    memcpy(a + lo, tmp + lo, (hi - lo) * sizeof *a);
    return inv;
}

static long bottom_up_merge_count(int *a, size_t n, Count *c)
{
    int *tmp = malloc(n * sizeof *tmp);
    if (!tmp) return -1;
    for (size_t width = 1; width < n; width *= 2)
        for (size_t lo = 0; lo + width < n; lo += 2 * width) {
            size_t mid = lo + width, hi = lo + 2 * width < n ? lo + 2 * width : n;
            merge_counted(a, tmp, lo, mid, hi, c);
        }
    free(tmp);
    return c->cmp;
}

static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 9.1: linear search over the 6-element demo, mean over hits = 3.5 */
    {
        int d[] = { 12, 5, 8, 30, 2, 19 };
        long tot = 0;
        for (int i = 0; i < 6; i++) { long c = 0; linear_search_counted(d, 6, d[i], &c); tot += c; }
        printf("9.1 mean comparisons n=6: %.1f\n", tot / 6.0);
        CHECK_CLOSE(tot / 6.0, 3.5, 1e-12, "ex 9.1");
    }
    /* 9.4: binary search probes for n = 10^9 -> 30; n = 2^32 -> 33 */
    {
        printf("9.4 floor(lg 1e9)+1 = %d, floor(lg 2^32)+1 = %d\n",
               floor_log2(1000000000u) + 1, floor_log2((size_t)1 << 32) + 1);
        CHECK(floor_log2(1000000000u) + 1 == 30 && floor_log2((size_t)1 << 32) + 1 == 33, "ex 9.4");
    }
    /* 9.5: search 30 and 31 in {2,5,8,12,19,30} */
    {
        int s[] = { 2, 5, 8, 12, 19, 30 }, it, it2;
        long r = binary_search_counted(s, 6, 30, &it);
        long r2 = binary_search_counted(s, 6, 31, &it2);
        printf("9.5 search 30: index %ld in %d probes; search 31: %ld in %d probes\n", r, it, r2, it2);
        CHECK(r == 5 && it == 2 && r2 == -1 && it2 == 2, "ex 9.5");
    }
    /* 9.8: bsearch for 12 -> index 3 */
    {
        int s[] = { 2, 5, 8, 12, 19, 30 }, k = 12;
        int *p = bsearch(&k, s, 6, sizeof *s, compare_ints_asc);
        printf("9.8 bsearch(12) -> %td\n", p - s);
        CHECK(p && p - s == 3, "ex 9.8");
    }
    /* 9.10: counts via bounds */
    {
        int a[] = { 1, 2, 2, 2, 3, 5, 5, 8 };
        size_t c5 = upper_bound(a, 8, 5) - lower_bound(a, 8, 5);
        size_t c4 = upper_bound(a, 8, 4) - lower_bound(a, 8, 4);
        printf("9.10 count(5) = %zu, count(4) = %zu\n", c5, c4);
        CHECK(c5 == 2 && c4 == 0, "ex 9.10");
    }
    /* 9.12: turtles and rabbits */
    {
        int a[] = { 2, 3, 4, 5, 1 }, b[] = { 5, 1, 2, 3, 4 };
        Count ca = { 0, 0, 0, 0 }, cb = { 0, 0, 0, 0 };
        bubble_counted(a, 5, &ca);
        bubble_counted(b, 5, &cb);
        printf("9.12 {2,3,4,5,1}: %ld passes %ld swaps; {5,1,2,3,4}: %ld passes %ld swaps\n",
               ca.passes, ca.moves, cb.passes, cb.moves);
        CHECK(ca.passes == 4 && ca.moves == 4 && cb.passes == 2 && cb.moves == 4, "ex 9.12");
    }
    /* 9.13: selection sort is not stable: (2a, 2b, 1) -> (1, 2b, 2a) */
    {
        Rec r[] = { { 2, 0, "a" }, { 2, 1, "b" }, { 1, 2, "c" } };
        for (size_t i = 0; i + 1 < 3; i++) {
            size_t m = i;
            for (size_t j = i + 1; j < 3; j++) if (r[j].key < r[m].key) m = j;
            if (m != i) { Rec t = r[i]; r[i] = r[m]; r[m] = t; }
        }
        printf("9.13 selection on (2a,2b,1c): %d%s %d%s %d%s\n", r[0].key, r[0].name, r[1].key, r[1].name, r[2].key, r[2].name);
        CHECK(strcmp(r[1].name, "b") == 0 && strcmp(r[2].name, "a") == 0, "ex 9.13");
    }
    /* 9.14: all-equal input */
    {
        int a[10], b[10];
        for (int i = 0; i < 10; i++) a[i] = b[i] = 7;
        Count cs = { 0, 0, 0, 0 }, cb = { 0, 0, 0, 0 };
        selection_counted(a, 10, &cs);
        bubble_counted(b, 10, &cb);
        printf("9.14 ten equal values: selection %ld swaps; bubble %ld pass, %ld comparisons\n",
               cs.moves, cb.passes, cb.cmp);
        CHECK(cs.moves == 0 && cb.passes == 1 && cb.cmp == 9, "ex 9.14");
    }
    /* 9.15: insertion on {2,3,4,5,1} */
    {
        int a[] = { 2, 3, 4, 5, 1 };
        Count c = { 0, 0, 0, 0 };
        insertion_counted(a, 5, &c);
        printf("9.15 {2,3,4,5,1}: %ld shifts, %ld comparisons\n", c.moves, c.cmp);
        CHECK(c.moves == 4 && c.cmp == 7, "ex 9.15");
    }
    /* 9.16: inversions of the reversal: n(n-1)/2 - I */
    {
        int a[DEMO_N];
        memcpy(a, DEMO, sizeof a);
        array_reverse(a, DEMO_N);
        printf("9.16 demo reversed: %ld inversions\n", count_inversions(a, DEMO_N));
        CHECK(count_inversions(a, DEMO_N) == 28 - 14, "ex 9.16");
    }
    /* 9.19 and 9.20: the random input of Examples 9.12 and 9.14 */
    {
        uint64_t saved = g_rng;
        g_rng = 0xC35D4A3D84540539ull;
        int a[100];
        for (int i = 0; i < 100; i++) a[i] = (int)(rng_next() % 1000);
        g_rng = saved;
        int minima = 0, m = a[0];
        for (int i = 1; i < 100; i++) if (a[i] < m) { m = a[i]; minima++; }
        int b[100];
        memcpy(b, a, sizeof b);
        Count ci = { 0, 0, 0, 0 }, cb = { 0, 0, 0, 0 };
        insertion_counted(b, 100, &ci);
        memcpy(b, a, sizeof b);
        bubble_counted(b, 100, &cb);
        printf("9.19 new strict minima %d; 2563 + 99 - %d = %ld comparisons\n", minima, minima, ci.cmp);
        printf("9.20 bubble passes on the random input: %ld\n", cb.passes);
        CHECK(minima == 7 && ci.cmp == 2563 + 99 - minima, "ex 9.19");
        CHECK(cb.passes == 98 && cb.cmp == 99 * 98 - 98 * 97 / 2, "ex 9.20");
    }
    /* 9.21: n = 1000 inversions: mean and standard deviation */
    {
        double mean = 1000.0 * 999 / 4, sd = sqrt(1000.0 * 999 * 2005 / 72);
        printf("9.21 n=1000: mean %.0f, sd %.1f\n", mean, sd);
        CHECK_CLOSE(mean, 249750.0, 1e-12, "ex 9.21 mean");
        CHECK_CLOSE(sd, 5274.4, 1e-5, "ex 9.21 sd");
    }
    /* 9.22: inversions counted by merge: demo 14, the 100 values 2563 */
    {
        int a[DEMO_N], t[DEMO_N];
        memcpy(a, DEMO, sizeof a);
        long i1 = merge_count_inv(a, t, 0, DEMO_N);
        uint64_t saved = g_rng;
        g_rng = 0xC35D4A3D84540539ull;
        int b[100], tb[100];
        for (int i = 0; i < 100; i++) b[i] = (int)(rng_next() % 1000);
        g_rng = saved;
        long i2 = merge_count_inv(b, tb, 0, 100);
        printf("9.22 merge-count inversions: demo %ld, 100 values %ld\n", i1, i2);
        CHECK(i1 == 14 && i2 == 2563, "ex 9.22");
    }
    /* 9.23: bottom-up merge sort: same counts on all perms of 8; differs at n = 5 */
    {
        int p[8] = { 0, 1, 2, 3, 4, 5, 6, 7 }, w[8];
        long worst = 0, total = 0;
        bool ok = true;
        do {
            memcpy(w, p, sizeof w);
            Count c = { 0, 0, 0, 0 };
            bottom_up_merge_count(w, 8, &c);
            ok &= is_sorted_int(w, 8);
            worst = c.cmp > worst ? c.cmp : worst;
            total += c.cmp;
        } while (next_permutation(p, 8));
        printf("9.23 bottom-up n=8: worst %ld, mean %.3f\n", worst, total / 40320.0);
        CHECK(ok && worst == 17 && fabs(total / 40320.0 - 15.733) < 5e-4, "ex 9.23");
        int q[5] = { 0, 1, 2, 3, 4 }, v[5];
        long wb = 0, wt = 0;
        do {
            memcpy(v, q, sizeof v);
            Count c = { 0, 0, 0, 0 }, d = { 0, 0, 0, 0 };
            bottom_up_merge_count(v, 5, &c);
            memcpy(v, q, sizeof v);
            merge_sort_counted(v, 5, &d);
            wb = c.cmp > wb ? c.cmp : wb;
            wt = d.cmp > wt ? d.cmp : wt;
        } while (next_permutation(q, 5));
        printf("9.23 n=5 worst: bottom-up %ld, top-down %ld\n", wb, wt);
        CHECK(wt == 8 && wb == 9, "ex 9.23 n=5");
    }
    /* 9.24: merge buffer for 10^8 ints = 400 MB */
    {
        printf("9.24 buffer for 1e8 ints: %zu MB\n", (size_t)100000000 * sizeof(int) / 1000000);
        CHECK((size_t)100000000 * sizeof(int) == 400000000u, "ex 9.24");
    }
    /* 9.25: worst-case merge comparisons for n = 1000 vs the bound */
    {
        long w1000 = merge_worst_formula(1000);
        double lb = lgamma(1001.0) / log(2.0);
        printf("9.25 merge worst n=1000: %ld; ceil(log2 1000!) = %.0f\n", w1000, ceil(lb));
        CHECK(w1000 == 8977 && (long)ceil(lb) == 8530, "ex 9.25");
    }
    /* 9.29: ceil(log2 n!) for n = 4, 5 */
    {
        printf("9.29 ceil(lg 4!) = %d, ceil(lg 5!) = %d, merge worst 5 = %ld\n",
               ceil_log2_factorial(4), ceil_log2_factorial(5), merge_worst_formula(5));
        CHECK(ceil_log2_factorial(4) == 5 && ceil_log2_factorial(5) == 7 && merge_worst_formula(5) == 8, "ex 9.29");
    }
    /* 9.31: Stirling for n = 8 */
    {
        double st = 8 * 3.0 - 8 * log2(exp(1.0)) + 0.5 * log2(2 * 3.14159265358979323846 * 8);
        printf("9.31 Stirling lg 8! ~ %.2f, exact %.2f, lg e = %.4f\n", st, log2(40320.0), log2(exp(1.0)));
        CHECK(fabs(st - 15.28) < 0.005 && fabs(log2(40320.0) - 15.30) < 0.005, "ex 9.31");
    }
    /* 9.32: comparator for doubles */
    {
        double a = 1.5, b = 2.5;
        int r = (a > b) - (a < b);
        printf("9.32 (1.5 > 2.5) - (1.5 < 2.5) = %d\n", r);
        CHECK(r == -1, "ex 9.32");
    }
    /* 9.35: x - y safe when values are in [0, INT_MAX] */
    {
        long long d1 = (long long)INT_MAX - 0, d2 = 0LL - INT_MAX;
        printf("9.35 extremes of x - y on [0, INT_MAX]: %lld and %lld\n", d1, d2);
        CHECK(d1 <= INT_MAX && d2 >= INT_MIN, "ex 9.35");
    }
    /* 9.38: range calls with cutoff 64 for n = 1024 */
    {
        int *w = malloc(1024 * sizeof *w), *t = malloc(1024 * sizeof *t);
        if (!w || !t) { free(w); free(t); CHECK(false, "malloc"); return; }
        for (int i = 0; i < 1024; i++) w[i] = (int)(rng_next() % 1000);
        Count c = { 0, 0, 0, 0 };
        hybrid_range(w, t, 0, 1024, 64, &c);
        printf("9.38 cutoff 64: %ld range calls\n", c.calls);
        CHECK(c.calls == 31 && is_sorted_int(w, 1024), "ex 9.38");
        free(w); free(t);
    }
}

int main(void)
{
    ex_9_1();  ex_9_2();  ex_9_3();  ex_9_4();  ex_9_5();  ex_9_6();  ex_9_7();
    ex_9_8();  ex_9_9();  ex_9_10(); ex_9_11(); ex_9_12(); ex_9_13(); ex_9_14();
    ex_9_15(); ex_9_16(); ex_9_17(); ex_9_18(); ex_9_19(); ex_9_20(); ex_9_21();
    ex_9_22(); ex_9_23(); ex_9_24(); ex_9_25(); ex_9_26(); ex_9_27(); ex_9_28();
    ex_9_29(); ex_9_30(); ex_9_31();
    exercise_answers();
    return book_finish(9);
}
