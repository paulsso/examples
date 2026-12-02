/* ============================================================================
 * ch07.c - worked examples for Chapter 7 (Dynamic Memory).
 *
 * Every number the chapter states is printed here and checked with CHECK or
 * CHECK_CLOSE. The course's own code (make_range, my_strdup, IntVector, ...)
 * is reused by including main.c with its main() renamed.
 *
 * The build adds AddressSanitizer, LeakSanitizer and UBSan. ASan replaces
 * glibc's malloc, so glibc's chunk layout (Section 7.3) cannot be measured
 * here: those examples compute the layout from glibc's formulas and compare
 * it with values measured on an unsanitized build (glibc 2.39, x86-64).
 * ========================================================================== */

#define main course_main
#include "../../main.c"
#undef main

#include "book_check.h"

#include <stdalign.h>
#include <stdint.h>

/* ---------------------------------------------------------------------------
 * Shared helpers
 * ------------------------------------------------------------------------- */

static void print_ints(const int *a, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        printf("%s%d", i ? " " : "", a[i]);
    }
}

/* A tracking allocator: counts calls, can fail the k-th call, and records
 * every live block so a test can see (and then repair) a leak. */
typedef struct {
    void *ptr;
    size_t size;
} LiveBlock;

enum { MAX_LIVE = 64 };
static LiveBlock g_live[MAX_LIVE];
static int g_nlive = 0;
static int g_calls = 0;
static int g_fail_at = 0; /* 0 = never fail */

static void t_reset(int fail_at)
{
    g_calls = 0;
    g_fail_at = fail_at;
}

static void *t_malloc(size_t n)
{
    g_calls++;
    if (g_calls == g_fail_at || g_nlive == MAX_LIVE) {
        return NULL;
    }
    void *p = malloc(n);
    if (p != NULL) {
        g_live[g_nlive].ptr = p;
        g_live[g_nlive].size = n;
        g_nlive++;
    }
    return p;
}

static void t_free(void *p)
{
    if (p == NULL) {
        return;
    }
    for (int i = 0; i < g_nlive; i++) {
        if (g_live[i].ptr == p) {
            g_live[i] = g_live[--g_nlive];
            break;
        }
    }
    free(p);
}

static size_t t_live_bytes(void)
{
    size_t total = 0;
    for (int i = 0; i < g_nlive; i++) {
        total += g_live[i].size;
    }
    return total;
}

static void t_free_all(void)
{
    while (g_nlive > 0) {
        t_free(g_live[g_nlive - 1].ptr);
    }
}

/* ---------------------------------------------------------------------------
 * 7.1  Storage duration and the heap
 * ------------------------------------------------------------------------- */

static int next_ticket(void)
{
    static int counter = 0;     /* static storage: one object for the program */
    return ++counter;
}

static int next_local(void)
{
    int counter = 0;            /* automatic storage: a new object each call */
    return ++counter;
}

static char *make_greeting(const char *name)
{
    char buf[64];               /* automatic: dies when the function returns */
    snprintf(buf, sizeof buf, "hello, %s", name);
    return my_strdup(buf);      /* allocated: lives until free */
}

enum { BIG_N = 1000 };

typedef void *(*AllocFn)(size_t);

static void *always_fail(size_t n)
{
    (void)n;
    return NULL;
}

static int *make_range_with(AllocFn alloc, size_t n)
{
    int *arr = alloc(n * sizeof *arr);
    if (arr == NULL) {
        return NULL;
    }
    for (size_t i = 0; i < n; i++) {
        arr[i] = (int)i;
    }
    return arr;
}

static void section_7_1(void)
{
    /* Example 7.1 */
    example("7.1", "Three lifetimes");
    int t[3], l[3];
    for (int i = 0; i < 3; i++) {
        t[i] = next_ticket();
        l[i] = next_local();
    }
    printf("static counter across three calls:    %d %d %d\n", t[0], t[1], t[2]);
    printf("automatic counter across three calls: %d %d %d\n", l[0], l[1], l[2]);
    CHECK(t[0] == 1 && t[1] == 2 && t[2] == 3, "static counter persists");
    CHECK(l[0] == 1 && l[1] == 1 && l[2] == 1, "automatic counter is fresh each call");
    int *r = make_range(5);
    CHECK(r != NULL, "make_range(5) succeeds");
    if (r != NULL) {
        printf("make_range(5) on the heap: ");
        print_ints(r, 5);
        printf(" (the caller frees it)\n");
        CHECK(r[0] == 0 && r[4] == 4, "range is 0..4");
        free(r);
    }

    /* Example 7.2 */
    example("7.2", "A heap string outlives the function that made it");
    char *g = make_greeting("world");
    CHECK(g != NULL, "make_greeting allocates");
    if (g != NULL) {
        printf("make_greeting(\"world\") -> \"%s\" (%zu chars, %zu bytes on the heap)\n",
               g, strlen(g), strlen(g) + 1);
        CHECK(strcmp(g, "hello, world") == 0 && strlen(g) == 12, "greeting text and length");
        free(g);
    }

    /* Example 7.3 */
    example("7.3", "A matrix too big for the stack");
    size_t stack_limit = 8u * 1024u * 1024u;
    size_t matrix_bytes = (size_t)BIG_N * BIG_N * sizeof(double);
    printf("default stack limit (ulimit -s 8192): %zu bytes\n", stack_limit);
    printf("double m[1000][1000] needs %zu bytes = %.2f MiB\n",
           matrix_bytes, (double)matrix_bytes / (1024.0 * 1024.0));
    CHECK(matrix_bytes == 8000000, "1000*1000*8 bytes");
    CHECK_CLOSE((double)matrix_bytes / 1048576.0, 7.63, 1e-3, "7.63 MiB");
    double (*m)[BIG_N] = malloc(BIG_N * sizeof *m);
    CHECK(m != NULL, "heap matrix allocated");
    if (m != NULL) {
        double sum = 0.0;
        for (int i = 0; i < BIG_N; i++) {
            for (int j = 0; j < BIG_N; j++) {
                m[i][j] = i + j;
            }
        }
        for (int i = 0; i < BIG_N; i++) {
            for (int j = 0; j < BIG_N; j++) {
                sum += m[i][j];
            }
        }
        printf("heap matrix filled with i + j: sum = %.0f\n", sum);
        CHECK(sum == 999000000.0, "sum of i+j = 2 * 1000 * (999*1000/2)");
        free(m);
    }

    /* Example 7.4 */
    example("7.4", "make_range and the sizeof *p idiom");
    int *arr = make_range(5);
    double *d = malloc(5 * sizeof *d);
    CHECK(arr != NULL && d != NULL, "allocations succeed");
    if (arr != NULL) {
        printf("make_range(5): ");
        print_int_array(arr, 5);
        printf("\n");
    }
    printf("bytes requested: 5 * sizeof *arr = %zu (int is %zu bytes)\n", 5 * sizeof *arr, sizeof *arr);
    printf("same idiom for double: 5 * sizeof *d = %zu\n", 5 * sizeof *d);
    CHECK(5 * sizeof *arr == 20 && 5 * sizeof *d == 40, "20 and 40 bytes");
    free(arr);
    free(d);

    /* Example 7.5 */
    example("7.5", "calloc returns zeroed memory");
    int *zeros = calloc(4, sizeof *zeros);
    double *dz = calloc(1, sizeof *dz);
    int **pz = calloc(1, sizeof *pz);
    CHECK(zeros != NULL && dz != NULL && pz != NULL, "calloc succeeds");
    if (zeros != NULL && dz != NULL && pz != NULL) {
        printf("calloc'd zeros: ");
        print_int_array(zeros, 4);
        printf("\n");
        printf("all-bits-zero double == 0.0: %s\n", *dz == 0.0 ? "yes" : "no");
        printf("all-bits-zero pointer == NULL: %s (true here, not promised by C11)\n",
               *pz == NULL ? "yes" : "no");
        CHECK(zeros[0] == 0 && zeros[3] == 0 && *dz == 0.0 && *pz == NULL, "zeroed values");
    }
    free(zeros);
    free(dz);
    free(pz);

    /* Example 7.6 */
    example("7.6", "realloc keeps the prefix");
    int *buf = malloc(4 * sizeof *buf);
    CHECK(buf != NULL, "malloc 4 ints");
    if (buf != NULL) {
        for (int i = 0; i < 4; i++) buf[i] = i + 1;
        printf("before: ");
        print_ints(buf, 4);
        printf(" (4 ints)\n");
        int *grown = realloc(buf, 8 * sizeof *grown);
        CHECK(grown != NULL, "realloc to 8 ints");
        if (grown != NULL) {
            buf = grown;
            for (int i = 4; i < 8; i++) buf[i] = i + 1;
            printf("after realloc to 8: ");
            print_ints(buf, 8);
            printf("\n");
            CHECK(buf[0] == 1 && buf[3] == 4 && buf[7] == 8, "prefix preserved");
            int *shrunk = realloc(buf, 2 * sizeof *shrunk);
            CHECK(shrunk != NULL, "realloc to 2 ints");
            if (shrunk != NULL) {
                buf = shrunk;
                printf("after shrinking to 2: ");
                print_ints(buf, 2);
                printf("\n");
                CHECK(buf[0] == 1 && buf[1] == 2, "shrink keeps the first two");
            }
        }
        free(buf);
    }
    int *fresh = realloc(NULL, 3 * sizeof *fresh);
    printf("realloc(NULL, 3 * sizeof(int)) acts as malloc: %s\n", fresh ? "got a block" : "NULL");
    CHECK(fresh != NULL, "realloc(NULL, n) == malloc(n)");
    free(fresh);

    /* Example 7.7 */
    example("7.7", "Alignment of malloc and aligned_alloc");
    printf("_Alignof(max_align_t) = %zu\n", alignof(max_align_t));
    CHECK(alignof(max_align_t) == 16, "max_align_t is 16-aligned on x86-64");
    int misaligned = 0;
    for (size_t n = 1; n <= 64; n++) {
        void *p = malloc(n);
        if (p == NULL || (uintptr_t)p % alignof(max_align_t) != 0) misaligned++;
        free(p);
    }
    printf("malloc(1) .. malloc(64): %d pointers not a multiple of 16\n", misaligned);
    CHECK(misaligned == 0, "malloc results are suitably aligned");
    void *a64 = aligned_alloc(64, 256);
    printf("aligned_alloc(64, 256): address mod 64 = %d\n", a64 ? (int)((uintptr_t)a64 % 64) : -1);
    CHECK(a64 != NULL && (uintptr_t)a64 % 64 == 0, "aligned_alloc honours 64");
    free(a64);

    /* Example 7.8 */
    example("7.8", "A zero-byte request");
    void *z = malloc(0);
    printf("malloc(0) on this platform: %s\n", z ? "a unique non-null pointer" : "NULL");
    printf("either way it may be passed to free, and never dereferenced\n");
    CHECK(z != NULL, "glibc and ASan both return a non-null pointer for malloc(0)");
    free(z);

    /* Example 7.9 */
    example("7.9", "Testing the failure path");
    int *ok = make_range_with(malloc, 3);
    int *bad = make_range_with(always_fail, 3);
    CHECK(ok != NULL && bad == NULL, "NULL propagates");
    if (ok != NULL) {
        printf("make_range_with(malloc, 3):      ");
        print_ints(ok, 3);
        printf("\n");
    }
    printf("make_range_with(always_fail, 3): %s\n", bad ? "a block" : "NULL, caller reports out of memory");
    free(ok);
}

/* ---------------------------------------------------------------------------
 * 7.2  Ownership and memory errors
 * ------------------------------------------------------------------------- */

typedef struct {
    char *name;
    double *values;
    int *index;
} Record;

static bool record_init(Record *r, size_t n)
{
    r->name = NULL;
    r->values = NULL;
    r->index = NULL;

    r->name = t_malloc(32);
    if (r->name == NULL) goto fail;
    r->values = t_malloc(n * sizeof *r->values);
    if (r->values == NULL) goto fail;
    r->index = t_malloc(n * sizeof *r->index);
    if (r->index == NULL) goto fail;
    return true;

fail:
    t_free(r->index);           /* free(NULL) is a no-op, so order is simple */
    t_free(r->values);
    t_free(r->name);
    r->name = NULL;
    r->values = NULL;
    r->index = NULL;
    return false;
}

static void record_free(Record *r)
{
    t_free(r->index);
    t_free(r->values);
    t_free(r->name);
    r->name = NULL;
    r->values = NULL;
    r->index = NULL;
}

static long parse_leaky(const char *line)
{
    char *buf = t_malloc(64);
    if (buf == NULL) return -2;
    snprintf(buf, 64, "%s", line);
    if (buf[0] == '#') {
        return -1;              /* comment line: BUG, buf leaks */
    }
    long value = strtol(buf, NULL, 10);
    t_free(buf);
    return value;
}

static long parse_fixed(const char *line)
{
    long value = -1;
    char *buf = t_malloc(64);
    if (buf == NULL) return -2;
    snprintf(buf, 64, "%s", line);
    if (buf[0] != '#') {
        value = strtol(buf, NULL, 10);
    }
    t_free(buf);                /* one exit, one free */
    return value;
}

#define FREE_AND_NULL(p) do { free(p); (p) = NULL; } while (0)

static char *join_words(const char *a, const char *b)
{
    int len = snprintf(NULL, 0, "%s %s", a, b);     /* measure */
    if (len < 0) return NULL;
    char *s = malloc((size_t)len + 1);              /* allocate, +1 for '\0' */
    if (s != NULL) {
        snprintf(s, (size_t)len + 1, "%s %s", a, b); /* fill */
    }
    return s;
}

/* ASan's shadow encoding for one heap block of n bytes, written into out. */
static void shadow_bytes(size_t n, char *out, size_t cap)
{
    size_t used = 0;
    out[0] = '\0';
    for (size_t granule = 0; granule * 8 < n; granule++) {
        size_t left = n - granule * 8;
        unsigned v = left >= 8 ? 0u : (unsigned)left;
        used += (size_t)snprintf(out + used, cap - used, "%s%02x", granule ? " " : "", v);
    }
}

static uint64_t shadow_addr(uint64_t addr)
{
    return (addr >> 3) + 0x7fff8000u;
}

static void section_7_2(void)
{
    /* Example 7.10 */
    example("7.10", "my_strdup and the +1");
    const char *src = "heap string";
    char *copy = my_strdup(src);
    CHECK(copy != NULL, "my_strdup allocates");
    if (copy != NULL) {
        printf("strlen(\"%s\") = %zu, my_strdup allocates %zu bytes\n", src, strlen(src), strlen(src) + 1);
        printf("my_strdup      : \"%s\"\n", copy);
        copy[0] = 'H';
        printf("after copy[0] = 'H': copy \"%s\", original \"%s\"\n", copy, src);
        CHECK(strlen(src) == 11 && strcmp(copy, "Heap string") == 0 && strcmp(src, "heap string") == 0,
              "independent copy");
        free(copy);
    }

    /* Example 7.11 */
    example("7.11", "vec_free leaves a safe, empty vector");
    IntVector v;
    vec_init(&v);
    vec_push(&v, 7);
    vec_free(&v);
    printf("after vec_free: data %s, size %zu, capacity %zu\n",
           v.data == NULL ? "NULL" : "set", v.size, v.capacity);
    CHECK(v.data == NULL && v.size == 0 && v.capacity == 0, "reset fields");
    vec_free(&v);
    printf("second vec_free: harmless, free(NULL) does nothing\n");
    bool pushed = vec_push(&v, 42);
    printf("reused after free: size %zu, capacity %zu, element %d\n", v.size, v.capacity, vec_get(&v, 0));
    CHECK(pushed && v.size == 1 && v.capacity == 4 && vec_get(&v, 0) == 42, "reuse after reset");
    vec_free(&v);

    /* Example 7.12 */
    example("7.12", "goto cleanup under injected failures");
    for (int k = 1; k <= 3; k++) {
        Record r;
        t_reset(k);
        bool okr = record_init(&r, 10);
        printf("failure at allocation %d: record_init %s, live blocks afterwards %d\n",
               k, okr ? "true" : "false", g_nlive);
        CHECK(!okr && g_nlive == 0, "no leak when allocation %d fails", k);
    }
    {
        Record r;
        t_reset(0);
        bool okr = record_init(&r, 10);
        int live = g_nlive;
        record_free(&r);
        printf("no failure: record_init %s, live blocks %d; after record_free %d\n",
               okr ? "true" : "false", live, g_nlive);
        CHECK(okr && live == 3 && g_nlive == 0, "three blocks, all freed");
    }

    /* Example 7.13 */
    example("7.13", "Finding a leak with a tracking allocator");
    t_reset(0);
    long v1 = parse_leaky("42");
    printf("parse_leaky(\"42\"):        %ld, live blocks afterwards %d\n", v1, g_nlive);
    CHECK(v1 == 42 && g_nlive == 0, "normal path frees");
    long v2 = parse_leaky("# comment");
    size_t leaked = t_live_bytes();
    printf("parse_leaky(\"# comment\"): %ld, live blocks afterwards %d (%zu bytes leaked)\n",
           v2, g_nlive, leaked);
    CHECK(v2 == -1 && g_nlive == 1 && leaked == 64, "early return leaks 64 bytes");
    t_free_all();               /* repair, so LeakSanitizer stays quiet */
    long v3 = parse_fixed("# comment");
    printf("parse_fixed(\"# comment\"): %ld, live blocks afterwards %d\n", v3, g_nlive);
    CHECK(v3 == -1 && g_nlive == 0, "fixed version frees");

    /* Example 7.14 */
    example("7.14", "FREE_AND_NULL");
    int *p = malloc(sizeof *p);
    CHECK(p != NULL, "malloc one int");
    FREE_AND_NULL(p);
    printf("after FREE_AND_NULL(p): p %s\n", p == NULL ? "== NULL" : "!= NULL");
    FREE_AND_NULL(p);
    printf("FREE_AND_NULL(p) again: free(NULL) does nothing, p still NULL\n");
    CHECK(p == NULL, "p nulled");

    /* Example 7.15 */
    example("7.15", "Measure, allocate, fill");
    const char *words[] = { "", "a", "heap string" };
    printf("bytes needed for \"\", \"a\", \"heap string\": %zu, %zu, %zu\n",
           strlen(words[0]) + 1, strlen(words[1]) + 1, strlen(words[2]) + 1);
    CHECK(strlen(words[0]) + 1 == 1 && strlen(words[1]) + 1 == 2 && strlen(words[2]) + 1 == 12, "1, 2, 12");
    char *j = join_words("heap", "string");
    CHECK(j != NULL, "join allocates");
    if (j != NULL) {
        printf("join_words(\"heap\", \"string\"): \"%s\" (%zu chars, %zu bytes allocated)\n",
               j, strlen(j), strlen(j) + 1);
        CHECK(strcmp(j, "heap string") == 0, "joined");
        free(j);
    }

    /* Example 7.16 */
    example("7.16", "Shadow bytes");
    char sb[64];
    uint64_t addr = 0x602000000010u;
    printf("shadow of 0x%012llx is 0x%012llx\n", (unsigned long long)addr,
           (unsigned long long)shadow_addr(addr));
    CHECK(shadow_addr(addr) == 0x0c047fff8002u, "(addr >> 3) + 0x7fff8000");
    size_t sizes[] = { 13, 16, 1 };
    const char *want[] = { "00 05", "00 00", "01" };
    for (size_t i = 0; i < 3; i++) {
        shadow_bytes(sizes[i], sb, sizeof sb);
        printf("malloc(%2zu): shadow %-5s then redzone\n", sizes[i], sb);
        CHECK(strcmp(sb, want[i]) == 0, "shadow for %zu", sizes[i]);
    }

    /* Example 7.17 */
    example("7.17", "Overflows near and far");
    long idx[] = { 100, 103, 104, 1000 };
    for (size_t i = 0; i < 4; i++) {
        long past = idx[i] * (long)sizeof(int) - 100 * (long)sizeof(int);
        int caught = past + (long)sizeof(int) <= 16;
        printf("a[%4ld]: %4ld bytes past the end -> %s\n", idx[i], past,
               caught ? "inside the minimum 16-byte redzone" : "beyond the minimum redzone");
    }
    CHECK(103 * 4 - 400 == 12 && 104 * 4 - 400 == 16 && 1000 * 4 - 400 == 3600, "offsets 12, 16, 3600");
}

/* ---------------------------------------------------------------------------
 * 7.3  Inside malloc (glibc formulas) and a toy allocator
 * ------------------------------------------------------------------------- */

enum { SIZE_SZ = 8, MALLOC_ALIGN = 16, MINSIZE = 32, PAGE = 4096, TCACHE_BINS = 64 };

/* glibc request2size: payload + one size field, rounded to 16, at least 32. */
static size_t request2size(size_t req)
{
    size_t sz = (req + SIZE_SZ + MALLOC_ALIGN - 1) & ~(size_t)(MALLOC_ALIGN - 1);
    return sz < MINSIZE ? MINSIZE : sz;
}

static int tcache_index(size_t chunk)
{
    size_t idx = (chunk - MINSIZE + MALLOC_ALIGN - 1) / MALLOC_ALIGN;
    return idx < TCACHE_BINS ? (int)idx : -1;
}

static size_t mmap_chunk(size_t req)
{
    size_t nb = request2size(req);
    return (nb + SIZE_SZ + PAGE - 1) / PAGE * PAGE;
}

typedef struct {
    size_t size;      /* payload bytes after this header */
    size_t free;      /* 1 = free; size_t keeps the header 16 bytes */
} BlockHeader;

enum { ARENA_SIZE = 4096, ARENA_ALIGN = 16 };
static unsigned char *g_arena;

static BlockHeader *blk_next(BlockHeader *b)
{
    unsigned char *n = (unsigned char *)b + sizeof *b + b->size;
    return n < g_arena + ARENA_SIZE ? (BlockHeader *)n : NULL;
}

static void arena_init(void)
{
    BlockHeader *b = (BlockHeader *)g_arena;
    b->size = ARENA_SIZE - sizeof *b;
    b->free = 1;
}

static void *arena_alloc(size_t n)
{
    n = (n + ARENA_ALIGN - 1) & ~(size_t)(ARENA_ALIGN - 1);
    for (BlockHeader *b = (BlockHeader *)g_arena; b; b = blk_next(b)) {
        if (!b->free || b->size < n) continue;
        if (b->size >= n + sizeof *b + ARENA_ALIGN) {           /* split */
            BlockHeader *rest = (BlockHeader *)((unsigned char *)b + sizeof *b + n);
            rest->size = b->size - n - sizeof *b;
            rest->free = 1;
            b->size = n;
        }
        b->free = 0;
        return b + 1;
    }
    return NULL;
}

static void arena_free(void *p)
{
    ((BlockHeader *)p - 1)->free = 1;
    for (BlockHeader *b = (BlockHeader *)g_arena; b; b = blk_next(b)) {
        BlockHeader *n;
        while (b->free && (n = blk_next(b)) != NULL && n->free) {
            b->size += sizeof *n + n->size;                     /* coalesce */
        }
    }
}

static void arena_stats(int *blocks, size_t *free_total, size_t *largest)
{
    *blocks = 0;
    *free_total = 0;
    *largest = 0;
    for (BlockHeader *b = (BlockHeader *)g_arena; b; b = blk_next(b)) {
        (*blocks)++;
        if (b->free) {
            *free_total += b->size;
            if (b->size > *largest) *largest = b->size;
        }
    }
}

/* Invariants: blocks tile the arena, no two adjacent free blocks,
 * every payload 16-aligned relative to the (16-aligned) arena. */
static bool arena_invariants(void)
{
    size_t covered = 0;
    BlockHeader *prev = NULL;
    for (BlockHeader *b = (BlockHeader *)g_arena; b; b = blk_next(b)) {
        covered += sizeof *b + b->size;
        if (((unsigned char *)(b + 1) - g_arena) % ARENA_ALIGN != 0) return false;
        if (prev != NULL && prev->free && b->free) return false;
        prev = b;
    }
    return covered == ARENA_SIZE;
}

static uint32_t lcg(uint32_t *s)
{
    *s = *s * 1103515245u + 12345u;
    return *s >> 8;
}

static void section_7_3(void)
{
    /* Example 7.18 */
    example("7.18", "Chunk sizes for five requests");
    size_t req[] = { 1, 24, 25, 100, 1000 };
    /* measured with malloc_usable_size and pointer differences, glibc 2.39 */
    size_t meas_usable[] = { 24, 24, 40, 104, 1000 };
    size_t meas_next[] = { 32, 32, 48, 112, 1008 };
    for (size_t i = 0; i < 5; i++) {
        size_t chunk = request2size(req[i]);
        printf("malloc(%zu): usable %zu, next block +%zu\n", req[i], chunk - SIZE_SZ, chunk);
        CHECK(chunk - SIZE_SZ == meas_usable[i] && chunk == meas_next[i], "request %zu", req[i]);
    }

    /* Example 7.19 */
    example("7.19", "Decoding size fields");
    size_t fields[] = { 0x71, 0x31002, 0x30d51 };
    size_t want_size[] = { 112, 200704, 200016 };
    for (size_t i = 0; i < 3; i++) {
        size_t f = fields[i];
        printf("size field 0x%-6zx -> chunk %6zu bytes, PREV_INUSE %zu, IS_MMAPPED %zu, NON_MAIN_ARENA %zu\n",
               f, f & ~(size_t)7, f & 1, (f >> 1) & 1, (f >> 2) & 1);
        CHECK((f & ~(size_t)7) == want_size[i], "size of field %zx", f);
    }
    CHECK(200704 == 49 * 4096, "200704 bytes is 49 pages");

    /* Example 7.20 */
    example("7.20", "The price of small objects");
    size_t nodes = 1000, node = 16;
    size_t separate = nodes * request2size(node);
    size_t one = request2size(nodes * node);
    printf("1000 separate 16-byte nodes: %6zu bytes of heap (%.1f%% overhead)\n",
           separate, 100.0 * (double)(separate - nodes * node) / (double)separate);
    printf("one array of 1000 nodes:     %6zu bytes of heap (%.1f%% overhead)\n",
           one, 100.0 * (double)(one - nodes * node) / (double)one);
    CHECK(separate == 32000 && one == 16016, "32000 vs 16016");

    /* Example 7.21 */
    example("7.21", "Which tcache bin?");
    size_t treq[] = { 1, 24, 25, 100, 1000, 1032, 1033 };
    int want_bin[] = { 0, 0, 1, 5, 61, 63, -1 };
    for (size_t i = 0; i < 7; i++) {
        size_t chunk = request2size(treq[i]);
        int bin = tcache_index(chunk);
        if (bin >= 0) {
            printf("request %4zu -> chunk %4zu -> tcache bin %2d\n", treq[i], chunk, bin);
        } else {
            printf("request %4zu -> chunk %4zu -> too large for the 64 tcache bins\n", treq[i], chunk);
        }
        CHECK(bin == want_bin[i], "bin for %zu", treq[i]);
    }

    /* Example 7.22 */
    example("7.22", "Where 200,000 bytes come from");
    size_t threshold = 128 * 1024;
    size_t big = 200000;
    size_t mm = mmap_chunk(big);
    printf("malloc(200000), threshold %zu: mmap, chunk %zu bytes (%zu pages), usable %zu\n",
           threshold, mm, mm / PAGE, mm - 2 * SIZE_SZ);
    threshold = mm;             /* free() of an mmapped chunk raises the threshold */
    printf("free() unmaps it and raises the threshold to %zu\n", threshold);
    size_t heap = request2size(big);
    printf("malloc(200000) again: %s, chunk %zu bytes, usable %zu\n",
           heap < threshold ? "heap" : "mmap", heap, heap - SIZE_SZ);
    CHECK(mm - 16 == 200688 && heap - 8 == 200008 && heap < threshold,
          "matches measured usable sizes 200688 and 200008");

    /* Example 7.23 */
    example("7.23", "How many arenas?");
    int cores[] = { 1, 4, 16 };
    for (size_t i = 0; i < 3; i++) {
        int limit = cores[i] * (sizeof(long) == 4 ? 2 : 8);
        printf("cores %2d -> at most %3d arenas\n", cores[i], limit);
        CHECK(limit == 8 * cores[i], "8 per core on LP64");
    }

    /* Examples 7.24 - 7.27: the toy allocator */
    g_arena = malloc(ARENA_SIZE);
    CHECK(g_arena != NULL, "malloc arena");
    if (g_arena == NULL) return;

    example("7.24", "Three allocations in a fresh arena");
    arena_init();
    unsigned char *a = arena_alloc(100), *b = arena_alloc(200), *c = arena_alloc(100);
    printf("alloc 100/200/100 -> payload offsets %td, %td, %td\n", a - g_arena, b - g_arena, c - g_arena);
    printf("rounded sizes 112, 208, 112; each preceded by a 16-byte header\n");
    CHECK(a - g_arena == 16 && b - a == 16 + 112 && c - b == 16 + 208, "offsets 16, 144, 368");
    int blocks;
    size_t free_total, largest;
    arena_stats(&blocks, &free_total, &largest);
    printf("remaining free block: %zu bytes at header offset %td\n", largest, c - g_arena + 112);
    CHECK(blocks == 4 && largest == 3600 && free_total == 3600, "tail block 3600");

    example("7.25", "First fit reuses a hole, freeing merges neighbours");
    arena_free(b);
    unsigned char *d = arena_alloc(150);
    printf("free(b); d = alloc(150): d %s b (offset %td)\n", d == b ? "==" : "!=", d - g_arena);
    CHECK(d == b, "first fit reuses b's 208-byte hole");
    arena_stats(&blocks, &free_total, &largest);
    printf("the 208-byte hole split into 160 for d and a free 32-byte remainder\n");
    CHECK(blocks == 5 && free_total == 3632, "split leaves 32 free");
    arena_free(a);
    arena_free(c);
    arena_free(d);
    arena_stats(&blocks, &free_total, &largest);
    printf("after freeing everything: %d block, %zu bytes free\n", blocks, free_total);
    CHECK(blocks == 1 && free_total == ARENA_SIZE - sizeof(BlockHeader), "coalescing restores one block");

    example("7.26", "External fragmentation");
    arena_init();
    a = arena_alloc(100);
    b = arena_alloc(200);
    c = arena_alloc(100);
    arena_free(b);
    d = arena_alloc(150);
    arena_free(a);
    arena_stats(&blocks, &free_total, &largest);
    printf("after free(a): %d blocks, %zu bytes free, largest hole %zu\n", blocks, free_total, largest);
    void *e = arena_alloc(free_total);
    printf("alloc(%zu): %s\n", free_total, e ? "succeeds" : "fails although that many bytes are free");
    CHECK(blocks == 5 && free_total == 3744 && largest == 3600 && e == NULL, "3744 free, 3600 largest");
    size_t internal = (size_t)(160 - 150) + (112 - 100);
    printf("internal fragmentation in the live blocks d and c: %zu bytes of rounding\n", internal);
    CHECK(internal == 22, "rounding waste 10 + 12");
    arena_free(c);
    arena_free(d);

    example("7.27", "Invariants under a random workload");
    arena_init();
    void *slots[32] = { 0 };
    uint32_t seed = 12345u;
    int allocs = 0, frees = 0, failures = 0, violations = 0;
    for (int step = 0; step < 2000; step++) {
        uint32_t k = lcg(&seed) % 32;
        if (slots[k] == NULL) {
            size_t n = 1 + lcg(&seed) % 300;
            slots[k] = arena_alloc(n);
            if (slots[k] != NULL) {
                allocs++;
                memset(slots[k], 0xAB, n);     /* the payload's first store sets its type */
            } else {
                failures++;
            }
        } else {
            arena_free(slots[k]);
            slots[k] = NULL;
            frees++;
        }
        if (!arena_invariants()) violations++;
    }
    for (int k = 0; k < 32; k++) {
        if (slots[k] != NULL) arena_free(slots[k]);
    }
    arena_stats(&blocks, &free_total, &largest);
    printf("2000 random steps (seed 12345): every step tiled the arena with no adjacent free blocks: %s\n",
           violations == 0 ? "yes" : "no");
    printf("arena alignment: %s; after freeing the survivors: %d block\n",
           (uintptr_t)g_arena % 16 == 0 ? "16" : "not 16", blocks);
    CHECK(violations == 0 && blocks == 1 && allocs > 0 && frees > 0, "invariants hold");
    CHECK(sizeof(BlockHeader) == 16 && alignof(BlockHeader) == 8, "header 16 bytes, alignment 8");
    (void)failures;
    free(g_arena);
    g_arena = NULL;
}

/* ---------------------------------------------------------------------------
 * 7.4  Growable arrays
 * ------------------------------------------------------------------------- */

static void *(*g_realloc_hook)(void *, size_t) = realloc;

static void *realloc_fail(void *p, size_t n)
{
    (void)p;
    (void)n;
    return NULL;
}

/* The course's vec_push, with realloc replaced by a hook for testing. */
static bool vec_push_hooked(IntVector *v, int value)
{
    if (v->size == v->capacity) {
        size_t new_capacity = (v->capacity == 0) ? 4 : v->capacity * 2;
        int *new_data = g_realloc_hook(v->data, new_capacity * sizeof *new_data);
        if (new_data == NULL) {
            return false;
        }
        v->data = new_data;
        v->capacity = new_capacity;
    }
    v->data[v->size++] = value;
    return true;
}

static bool vec_try_get(const IntVector *v, size_t index, int *out)
{
    if (index >= v->size) {
        return false;
    }
    *out = v->data[index];
    return true;
}

typedef size_t (*GrowthPolicy)(size_t cap);
static size_t grow_double(size_t cap) { return cap ? cap * 2 : 4; }
static size_t grow_half(size_t cap)   { return cap ? cap + cap / 2 : 4; }
static size_t grow_add16(size_t cap)  { return cap + 16; }

static unsigned long long copies_for(GrowthPolicy grow, size_t n, size_t *final_cap, int *growths)
{
    unsigned long long copies = 0;
    size_t cap = 0;
    int g = 0;
    while (cap < n) {
        copies += cap;              /* realloc moves `size == cap` elements */
        cap = grow(cap);
        g++;
    }
    *final_cap = cap;
    if (growths) *growths = g;
    return copies;
}

static bool checked_mul(size_t a, size_t b, size_t *out)
{
    if (b != 0 && a > SIZE_MAX / b) {
        return false;
    }
    *out = a * b;
    return true;
}

/* Element copies for `ops` alternating push/pop starting full at cap. */
static unsigned long long thrash(size_t cap, int ops, int shrink_div)
{
    size_t size = cap;
    unsigned long long copies = 0;
    for (int i = 0; i < ops; i++) {
        if (i % 2 == 0) {                       /* push */
            if (size == cap) { copies += size; cap *= 2; }
            size++;
        } else {                                /* pop */
            size--;
            if (size == cap / (size_t)shrink_div && cap > 4) { copies += size; cap /= 2; }
        }
    }
    return copies;
}

/* First growth k at which the freed blocks 1, g, ..., g^(k-2) hold g^k. */
static int first_reuse(double g, int max_k, double *freed, double *request)
{
    for (int k = 2; k <= max_k; k++) {
        double sum = 0.0;
        for (int i = 0; i <= k - 2; i++) sum += pow(g, i);
        if (sum >= pow(g, k)) {
            *freed = sum;
            *request = pow(g, k);
            return k;
        }
    }
    return 0;
}

static void section_7_4(void)
{
    /* Example 7.28 */
    example("7.28", "Ten squares");
    IntVector v;
    vec_init(&v);
    size_t caps[3];
    int ncaps = 0;
    size_t last = 0;
    for (int i = 1; i <= 10; i++) {
        vec_push(&v, i * i);
        if (v.capacity != last) {
            if (ncaps < 3) caps[ncaps] = v.capacity;
            ncaps++;
            last = v.capacity;
        }
    }
    printf("vector of squares (size %zu, capacity %zu): ", v.size, v.capacity);
    print_int_array(v.data, v.size);
    printf("\n");
    printf("vec_get(&v, 3) = %d\n", vec_get(&v, 3));
    printf("capacity went 0 -> %zu -> %zu -> %zu (%d reallocations)\n", caps[0], caps[1], caps[2], ncaps);
    CHECK(v.size == 10 && v.capacity == 16 && vec_get(&v, 3) == 16 && ncaps == 3 &&
          caps[0] == 4 && caps[1] == 8 && caps[2] == 16, "course demo values");
    vec_free(&v);

    /* Example 7.29 */
    example("7.29", "A failing realloc leaves the vector intact");
    vec_init(&v);
    for (int i = 1; i <= 4; i++) vec_push_hooked(&v, i);
    printf("pushed 1..4: size %zu, capacity %zu\n", v.size, v.capacity);
    g_realloc_hook = realloc_fail;
    bool r1 = vec_push_hooked(&v, 5);
    printf("push 5 with a failing realloc: %s; size %zu, capacity %zu, contents ",
           r1 ? "true" : "false", v.size, v.capacity);
    print_ints(v.data, v.size);
    printf("\n");
    CHECK(!r1 && v.size == 4 && v.capacity == 4 && v.data[3] == 4, "old buffer intact");
    g_realloc_hook = realloc;
    bool r2 = vec_push_hooked(&v, 5);
    printf("push 5 with the real realloc:  %s; size %zu, capacity %zu\n", r2 ? "true" : "false", v.size, v.capacity);
    CHECK(r2 && v.size == 5 && v.capacity == 8, "growth succeeds");
    vec_free(&v);

    /* Example 7.30 */
    example("7.30", "A non-aborting bounds check");
    vec_init(&v);
    for (int i = 1; i <= 3; i++) vec_push(&v, 10 * i);
    int out = 0;
    bool g1 = vec_try_get(&v, 2, &out);
    printf("vec_try_get(&v, 2): %s, value %d\n", g1 ? "true" : "false", out);
    out = -1;
    bool g2 = vec_try_get(&v, 3, &out);
    printf("vec_try_get(&v, 3): %s, out unchanged (%d); size is %zu, capacity %zu\n",
           g2 ? "true" : "false", out, v.size, v.capacity);
    CHECK(g1 && !g2 && out == -1 && v.size == 3 && v.capacity == 4, "index 3 rejected although capacity is 4");
    vec_free(&v);

    /* Example 7.31 */
    example("7.31", "A million pushes");
    size_t n = 1000000, last_cap = 0;
    int reallocs = 0;
    unsigned long long copies = 0;
    bool ok = true;
    vec_init(&v);
    for (size_t i = 0; i < n; i++) {
        size_t before = v.size;
        ok &= vec_push(&v, (int)i);
        if (v.capacity != last_cap) {
            reallocs++;
            copies += before;
            last_cap = v.capacity;
        }
    }
    printf("vec_push x 10^6: %d reallocations, final capacity %zu\n", reallocs, v.capacity);
    printf("elements copied by realloc: %llu = 4 + 8 + ... + 524288 (%.2f per push)\n",
           copies, (double)copies / (double)n);
    CHECK(ok && v.size == n && vec_get(&v, 999999) == 999999 && reallocs == 19 && v.capacity == 1048576,
          "capacities 4, 8, ..., 2^20: 19 reallocations");
    CHECK(copies == 1048576 - 4 && copies <= 2 * n, "copies = cap - 4 <= 2n");
    vec_free(&v);

    /* Example 7.32 */
    example("7.32", "The potential function at work");
    {
        long long size = 0, cap = 0, phi = 0, total_actual = 0;
        long long first_amortized = 0;
        long long max_amort = -1000, min_amort = 1000;
        for (size_t i = 1; i <= n; i++) {
            long long actual = 1;
            if (size == cap) {
                actual += size;
                cap = cap ? 2 * cap : 4;
            }
            size++;
            long long new_phi = 2 * size - cap;
            long long amortized = actual + (new_phi - phi);
            phi = new_phi;
            total_actual += actual;
            if (i == 1) {
                first_amortized = amortized;
            } else {
                if (amortized > max_amort) max_amort = amortized;
                if (amortized < min_amort) min_amort = amortized;
            }
        }
        printf("push 1: actual cost 1, Phi goes 0 -> -2, amortized cost %lld\n", first_amortized);
        if (min_amort == max_amort) {
            printf("pushes 2 .. 10^6: amortized cost exactly %lld every time\n", min_amort);
        } else {
            printf("pushes 2 .. 10^6: amortized cost between %lld and %lld\n", min_amort, max_amort);
        }
        printf("total actual cost %lld <= 3n + 2 = %lld; final Phi = %lld\n",
               total_actual, 3 * (long long)n + 2, phi);
        CHECK(first_amortized == -1 && min_amort == 3 && max_amort == 3, "amortized cost exactly 3");
        CHECK(total_actual == 2048572 && total_actual == -1 + 3 * ((long long)n - 1) - phi, "telescoping sum");
    }

    /* Example 7.33 */
    example("7.33", "Three growth policies");
    struct { const char *name; GrowthPolicy grow; } policies[] = {
        { "x2  ", grow_double }, { "x1.5", grow_half }, { "+16 ", grow_add16 },
    };
    unsigned long long want_copies[] = { 1048572ull, 2099747ull, 31249500000ull };
    size_t want_cap[] = { 1048576, 1049869, 1000000 };
    for (size_t i = 0; i < 3; i++) {
        size_t cap;
        unsigned long long cp = copies_for(policies[i].grow, n, &cap, NULL);
        printf("growth %s: %12llu element copies (%9.2f per push), final capacity %zu\n",
               policies[i].name, cp, (double)cp / (double)n, cap);
        CHECK(cp == want_copies[i] && cap == want_cap[i], "policy %s", policies[i].name);
    }
    CHECK(31249500000ull == 16ull * 62500ull * 62499ull / 2ull, "additive: 16 * m(m-1)/2 with m = 62500");

    /* Example 7.34 */
    example("7.34", "When can freed buffers be reused?");
    double freed, request;
    double gs[] = { 1.5, 1.6, 2.0 };
    int want_k[] = { 5, 8, 0 };
    for (size_t i = 0; i < 3; i++) {
        int k = first_reuse(gs[i], 200, &freed, &request);
        if (k) {
            printf("g = %.1f: freed blocks first hold the request at growth %d (%.3f >= %.3f)\n",
                   gs[i], k, freed, request);
        } else {
            printf("g = %.1f: never within 200 growths (freed sum < half the request)\n", gs[i]);
        }
        CHECK(k == want_k[i], "first reuse for g = %.1f", gs[i]);
    }
    {
        /* integer capacities of grow_half: 4, 6, 9, 13, 19, ... */
        size_t cs[16];
        cs[0] = 4;
        for (int i = 1; i < 16; i++) cs[i] = grow_half(cs[i - 1]);
        int found = -1;
        for (int k = 2; k < 16 && found < 0; k++) {
            size_t sum = 0;
            for (int i = 0; i <= k - 2; i++) sum += cs[i];
            if (sum >= cs[k]) found = k;
        }
        printf("course-style x1.5 from 4: growing %zu -> %zu, the freed %zu + %zu + %zu = %zu suffice\n",
               cs[found - 1], cs[found], cs[0], cs[1], cs[2], cs[0] + cs[1] + cs[2]);
        CHECK(found == 4 && cs[3] == 13 && cs[4] == 19 && cs[0] + cs[1] + cs[2] == 19, "13 -> 19 reuses 19");
    }

    /* Example 7.35 */
    example("7.35", "A wrapped request");
    size_t huge = SIZE_MAX / 2 + 2;
    size_t wrapped = huge * sizeof(int);
    printf("(SIZE_MAX/2 + 2) * sizeof(int) wraps to %zu bytes\n", wrapped);
    size_t prod = 0;
    bool c1 = checked_mul(huge, sizeof(int), &prod);
    printf("checked_mul(SIZE_MAX/2 + 2, 4): %s\n", c1 ? "accepted" : "refused");
    bool c2 = checked_mul(1000000, sizeof(int), &prod);
    printf("checked_mul(1000000, 4): %s, %zu bytes\n", c2 ? "accepted" : "refused", prod);
    size_t bprod;
    bool b1 = __builtin_mul_overflow(huge, sizeof(int), &bprod);
    bool b2 = __builtin_mul_overflow((size_t)1000000, sizeof(int), &bprod);
    printf("__builtin_mul_overflow agrees: %s\n", (b1 == !c1 && b2 == !c2) ? "yes" : "no");
    CHECK(wrapped == 4 && huge > SIZE_MAX / sizeof(int) && !c1 && c2 && prod == 4000000 && b1 && !b2,
          "guard with n > SIZE_MAX / size before malloc");

    /* Example 7.36 */
    example("7.36", "Shrink at a quarter, not a half");
    unsigned long long half = thrash(1024, 1000, 2);
    unsigned long long quarter = thrash(1024, 1000, 4);
    printf("start full at size 1024, then push, pop, push, pop, ... (1000 operations)\n");
    printf("shrink when size == cap/2: %7llu element copies (%6.1f per operation)\n", half, (double)half / 1000.0);
    printf("shrink when size == cap/4: %7llu element copies (%6.1f per operation)\n", quarter, (double)quarter / 1000.0);
    CHECK(half == 1024000ull && quarter == 1024ull, "thrashing vs not");
}

/* ---------------------------------------------------------------------------
 * Exercise answers (checked, not quoted)
 * ------------------------------------------------------------------------- */

static char *my_strndup(const char *s, size_t n)
{
    size_t len = 0;
    while (len < n && s[len] != '\0') len++;
    char *copy = malloc(len + 1);
    if (copy != NULL) {
        memcpy(copy, s, len);
        copy[len] = '\0';
    }
    return copy;
}

static char *repeat(const char *s, size_t k)
{
    size_t len = strlen(s), total;
    if (!checked_mul(len, k, &total) || total == SIZE_MAX) return NULL;
    char *out = malloc(total + 1);
    if (out == NULL) return NULL;
    for (size_t i = 0; i < k; i++) memcpy(out + i * len, s, len);
    out[total] = '\0';
    return out;
}

static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 7.2: static and automatic counters after four calls */
    int last_t = 0, last_l = 0;
    for (int i = 0; i < 4; i++) { last_t = next_ticket(); last_l = next_local(); }
    CHECK(last_t == 7 && last_l == 1, "ex 7.2: tickets continue at 4..7, local stays 1");

    /* 7.3: largest square double matrix within an 8 MiB stack */
    CHECK(1023ul * 1023ul * 8ul == 8372232ul && 1024ul * 1024ul * 8ul == 8388608ul &&
          8388608ul - 8372232ul == 16376ul, "ex 7.3");

    /* 7.6: sizeof(p) versus sizeof *p for n = 10 */
    int *p = NULL;
    CHECK(10 * sizeof(p) == 80 && 10 * sizeof *p == 40, "ex 7.6: 80 vs 40 bytes");

    /* 7.9: rounding to 16 */
    size_t in[] = { 1, 16, 17, 100 }, out[] = { 16, 16, 32, 112 };
    for (int i = 0; i < 4; i++) CHECK(((in[i] + 15) & ~(size_t)15) == out[i], "ex 7.9 %zu", in[i]);

    /* 7.10: aligned_alloc size rounded up to a multiple of 64 */
    CHECK(((100 + 63) & ~(size_t)63) == 128, "ex 7.10: 128");

    /* 7.13: my_strndup */
    char *s = my_strndup("heap string", 4);
    CHECK(s != NULL && strcmp(s, "heap") == 0, "ex 7.13");
    free(s);
    s = my_strndup("ab", 10);
    CHECK(s != NULL && strcmp(s, "ab") == 0, "ex 7.13 short source");
    free(s);

    /* 7.17: concat buffer short by one */
    CHECK(strlen("heap") + strlen("string") == 10, "ex 7.17: 10 allocated, 11 needed");

    /* 7.19: repeat */
    s = repeat("ab", 3);
    CHECK(s != NULL && strcmp(s, "ababab") == 0, "ex 7.19");
    free(s);
    CHECK(repeat("ab", SIZE_MAX / 2 + 1) == NULL, "ex 7.19 overflow refused");

    /* 7.21, 7.22: shadow */
    char sb[64];
    shadow_bytes(20, sb, sizeof sb);
    CHECK(strcmp(sb, "00 00 04") == 0, "ex 7.21: malloc(20)");
    shadow_bytes(8, sb, sizeof sb);
    CHECK(strcmp(sb, "00") == 0, "ex 7.21: malloc(8)");
    CHECK(shadow_addr(0x602000000040u) == 0x0c047fff8008u &&
          shadow_addr(0x602000000040u) - shadow_addr(0x602000000010u) == 6, "ex 7.22");

    /* 7.24: measured chunk sizes for 40, 120, 1033 */
    CHECK(request2size(40) == 48 && request2size(120) == 128 && request2size(1033) == 1056, "ex 7.24 chunks");
    CHECK(request2size(40) - 8 == 40 && request2size(120) - 8 == 120 && request2size(1033) - 8 == 1048,
          "ex 7.24 usable (measured 40, 120, 1048)");

    /* 7.25: decode 0x421 */
    CHECK((0x421 & ~7) == 1056 && (0x421 & 1) == 1, "ex 7.25");

    /* 7.26: a doubly linked node, with a 1-byte field in two places */
    struct Node2 { int key; struct Node2 *prev, *next; };
    struct Node3 { int key; char tag; struct Node3 *prev, *next; };
    struct Node4 { int key; struct Node4 *prev, *next; char tag; };
    CHECK(sizeof(struct Node2) == 24 && sizeof(struct Node3) == 24 && sizeof(struct Node4) == 32,
          "ex 7.26: sizes 24, 24, 32 on LP64");
    CHECK(request2size(24) == 32 && request2size(32) == 48 && 1000 * request2size(24) == 32000, "ex 7.26");

    /* 7.27: tcache bin for malloc(500) */
    CHECK(request2size(500) == 512 && tcache_index(512) == 30 && request2size(500) - 8 == 504, "ex 7.27: malloc(500)");

    /* 7.27: malloc(300000) via mmap (measured usable 303088) */
    CHECK(mmap_chunk(300000) == 303104 && mmap_chunk(300000) - 16 == 303088 && 303104 / 4096 == 74, "ex 7.27: malloc(300000)");

    /* 7.28: toy offsets for alloc(1), alloc(17) */
    g_arena = malloc(ARENA_SIZE);
    if (g_arena != NULL) {
        arena_init();
        unsigned char *x = arena_alloc(1), *y = arena_alloc(17);
        CHECK(x - g_arena == 16 && y - g_arena == 48, "ex 7.28: offsets 16 and 48");
        arena_free(y);
        arena_free(x);

        /* 7.29: first fit for 30 bytes in the fragmented state picks a's hole */
        arena_init();
        unsigned char *a = arena_alloc(100), *b = arena_alloc(200), *c = arena_alloc(100);
        arena_free(b);
        unsigned char *d = arena_alloc(150);
        arena_free(a);
        unsigned char *f = arena_alloc(30);
        int blocks;
        size_t free_total, largest;
        arena_stats(&blocks, &free_total, &largest);
        CHECK(f == a && blocks == 6, "ex 7.29: first fit splits the 112-byte hole");
        CHECK(free_total == 64 + 32 + 3600, "ex 7.29: holes 64, 32, 3600");
        arena_free(f);
        arena_free(c);
        arena_free(d);
        free(g_arena);
        g_arena = NULL;
    }

    /* 7.31: capacities after 1, 4, 5, 17, 100 pushes */
    size_t pushes[] = { 1, 4, 5, 17, 100 }, want[] = { 4, 4, 8, 32, 128 };
    for (int i = 0; i < 5; i++) {
        IntVector v;
        vec_init(&v);
        for (size_t k = 0; k < pushes[i]; k++) vec_push(&v, 0);
        CHECK(v.capacity == want[i], "ex 7.31: %zu pushes", pushes[i]);
        vec_free(&v);
    }

    /* 7.34: n = 1000 */
    size_t cap;
    int growths;
    unsigned long long cp = copies_for(grow_double, 1000, &cap, &growths);
    CHECK(cp == 1020 && cap == 1024 && growths == 9, "ex 7.34: 9 reallocations, 1020 copies");

    /* 7.35: additive estimate */
    CHECK_CLOSE(1e12 / 32.0, 3.125e10, 1e-12, "ex 7.35: n^2/(2k)");
    CHECK_CLOSE(31249500000.0 / 3.125e10, 0.99998, 1e-5, "ex 7.35: ratio");

    /* Section 7.4.2: 1.5 growth per-push copies between 2 and 3 */
    cp = copies_for(grow_half, 1000000, &cap, NULL);
    CHECK((double)cp / 1e6 > 2.0 && (double)cp / 1e6 < 3.0, "1.5x copies per push in [2, 3]");

    /* 7.37: 2^61 doubles */
    size_t n61 = (size_t)1 << 61;
    CHECK(n61 * sizeof(double) == 0, "ex 7.37: wraps to 0");

    /* 7.12: the heuristic overcommit refuses only requests above RAM + swap */
    long long ram_gib = 8, swap_gib = 4, request_gib = 10;
    printf("ex 7.12: RAM + swap = %lld GiB, request %lld GiB\n", ram_gib + swap_gib, request_gib);
    CHECK(ram_gib + swap_gib == 12 && request_gib <= ram_gib + swap_gib && request_gib > ram_gib,
          "ex 7.12: 10 GiB exceeds RAM but not RAM + swap");

    /* Section 7.4.2: exact total 3n - 4 - Phi_n, at most 3n - 4 for n >= 2, Phi_n >= -2 */
    {
        long long size = 0, cap = 0, total = 0;
        bool exact = true, bound = true, phi_ok = true;
        for (long long n = 1; n <= 100000; n++) {
            long long actual = 1;
            if (size == cap) { actual += size; cap = cap ? 2 * cap : 4; }
            size++;
            total += actual;
            long long phi = 2 * size - cap;
            if (total != 3 * n - 4 - phi) exact = false;
            if (n >= 2 && total > 3 * n - 4) bound = false;
            if (phi < -2 || total > 3 * n + 2) phi_ok = false;
        }
        printf("sec 7.4.2: total = 3n - 4 - Phi_n for n <= 10^5: %s; <= 3n - 4 for n >= 2: %s\n",
               exact ? "yes" : "no", bound ? "yes" : "no");
        CHECK(exact && bound && phi_ok, "sec 7.4.2: exact identity and both bounds");
    }
}

int main(void)
{
    section_7_1();
    section_7_2();
    section_7_3();
    section_7_4();
    exercise_answers();
    return book_finish(7);
}
