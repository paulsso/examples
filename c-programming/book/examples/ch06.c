/* ============================================================================
 * ch06.c - worked examples for Chapter 6 of the book:
 *          Structs, Enums and Unions.
 *
 * Every number quoted in book/06-structs-enums-unions.md is printed and
 * checked here: struct layouts (sizeof, _Alignof, offsetof), padding, the
 * course's Point / Student / Color / TaggedValue, enumerations, bit-fields,
 * unions and the legal ways to reinterpret bytes.
 *
 * Layout numbers are those of the book's platform (x86-64 Linux, GCC, glibc,
 * LP64). Each is also checked against a second, independent computation.
 * No undefined behaviour is executed: the strict-aliasing violations the
 * chapter discusses appear only in the text, never here.
 *
 * Build and check (from c-programming/):  make book-check CH=6
 * ========================================================================== */
#include "book_check.h"

/* Reuse the course's own Chapter 6 types and functions. */
#define main course_main
#include "../../main.c"
#undef main

#include <stdint.h>

/* ---------------------------------------------------------------------------
 * A tiny layout engine: given member sizes and alignments in declaration
 * order, compute offsets and the total size exactly as the System V ABI
 * does. Used to check offsetof/sizeof independently, and to search orders.
 * ------------------------------------------------------------------------- */
typedef struct {
    const char *name;
    size_t size;
    size_t align;
} Member;

static size_t round_up(size_t n, size_t a) { return (n + a - 1) / a * a; }

/* Lays out m[0..n-1]; writes offsets to off[] (may be NULL); returns size. */
static size_t layout(const Member *m, size_t n, size_t *off, size_t *align_out)
{
    size_t at = 0, align = 1;
    for (size_t k = 0; k < n; k++) {
        at = round_up(at, m[k].align);
        if (off) off[k] = at;
        at += m[k].size;
        if (m[k].align > align) align = m[k].align;
    }
    if (align_out) *align_out = align;
    return round_up(at, align);
}

/* Prints "a@0, pad 1..7, b@8, c@16, pad 17..23 -> 24 bytes". */
static void print_layout(const Member *m, size_t n)
{
    size_t off[16], align, size = layout(m, n, off, &align), at = 0;
    for (size_t k = 0; k < n; k++) {
        if (off[k] > at) printf("pad %zu..%zu, ", at, off[k] - 1);
        printf("%s@%zu, ", m[k].name, off[k]);
        at = off[k] + m[k].size;
    }
    if (size > at) printf("pad %zu..%zu ", at, size - 1);
    printf("-> %zu bytes\n", size);
}

/* ---------------------------------------------------------------------------
 * Types used by the examples.
 * ------------------------------------------------------------------------- */
struct Padded    { char a; double b; char c; };
struct Reordered { double b; char a; char c; };

typedef struct {
    const char *name;
    int port;
    int timeout_ms;
    bool verbose;
    double ratio;
} Config;

typedef struct {
    char *label;     /* points to storage owned by someone else */
    int count;
} Tag;

struct Node {
    int value;
    struct Node *next;
};

typedef struct {
    size_t len;
    double data[];   /* flexible array member (C99, C11 6.7.2.1p18) */
} Samples;

/* The struct of THEORY.md's exercise, in declaration order. */
struct Mixed      { char tag; double v; short s; char flag; int n; };
struct MixedBest  { double v; int n; short s; char tag; char flag; };
struct MixedWorst { char tag; double v; char flag; int n; short s; };

/* Pin the layouts the chapter relies on: the build fails if they change. */
_Static_assert(sizeof(Student) == 48, "Student is 48 bytes on LP64");
_Static_assert(offsetof(Student, id) == 32 && offsetof(Student, gpa) == 40,
               "Student member offsets");
_Static_assert(sizeof(TaggedValue) == 16 && offsetof(TaggedValue, as) == 8,
               "TaggedValue: 4-byte tag, 4 bytes padding, 8-byte union");

typedef enum { SHAPE_CIRCLE, SHAPE_SQUARE, SHAPE_TRIANGLE, SHAPE_COUNT } Shape;

static const char *const SHAPE_NAMES[SHAPE_COUNT] = {
    [SHAPE_CIRCLE]   = "circle",
    [SHAPE_SQUARE]   = "square",
    [SHAPE_TRIANGLE] = "triangle",
};

static Shape shape_from_name(const char *s)
{
    for (int k = 0; k < SHAPE_COUNT; k++)
        if (strcmp(s, SHAPE_NAMES[k]) == 0) return (Shape)k;
    return SHAPE_COUNT;   /* "not found" */
}

typedef enum { LIGHT_RED, LIGHT_RED_AMBER, LIGHT_GREEN, LIGHT_AMBER } Light;

static Light light_next(Light s)
{
    switch (s) {
    case LIGHT_RED:       return LIGHT_RED_AMBER;
    case LIGHT_RED_AMBER: return LIGHT_GREEN;
    case LIGHT_GREEN:     return LIGHT_AMBER;
    case LIGHT_AMBER:     return LIGHT_RED;
    }
    return LIGHT_RED;     /* unreachable for valid input */
}

static const char *light_name(Light s)
{
    switch (s) {
    case LIGHT_RED:       return "red";
    case LIGHT_RED_AMBER: return "red+amber";
    case LIGHT_GREEN:     return "green";
    case LIGHT_AMBER:     return "amber";
    }
    return "?";
}

static int light_seconds(Light s)
{
    switch (s) {
    case LIGHT_RED:       return 30;
    case LIGHT_RED_AMBER: return 2;
    case LIGHT_GREEN:     return 25;
    case LIGHT_AMBER:     return 3;
    }
    return 0;
}

enum Perm { PERM_READ = 1u << 0, PERM_WRITE = 1u << 1, PERM_EXEC = 1u << 2 };

static void perm_string(unsigned p, char out[4])
{
    out[0] = (p & PERM_READ)  ? 'r' : '-';
    out[1] = (p & PERM_WRITE) ? 'w' : '-';
    out[2] = (p & PERM_EXEC)  ? 'x' : '-';
    out[3] = '\0';
}

struct PermBits {
    unsigned read  : 1;
    unsigned write : 1;
    unsigned exec  : 1;
    unsigned level : 5;
};

static TaggedValue tv_int(int i)            { return (TaggedValue){ .tag = VALUE_INT,    .as.i = i }; }
static TaggedValue tv_double(double d)      { return (TaggedValue){ .tag = VALUE_DOUBLE, .as.d = d }; }
static TaggedValue tv_string(const char *s) { return (TaggedValue){ .tag = VALUE_STRING, .as.s = s }; }

/* Defined: a store through a character type may modify any object, so the
 * compiler must reload *i. (The int/float version in the text is the UB one.) */
static int alias_char(int *i, unsigned char *c)
{
    *i = 1;
    *c = 2;
    return *i;
}

/* Called here only with distinct objects, where it is well defined. */
static int alias(int *i, float *f)
{
    *i = 1;
    *f = 2.0f;
    return *i;
}

static uint32_t float_bits(float x)
{
    uint32_t u;
    memcpy(&u, &x, sizeof u);
    return u;
}

static float q_rsqrt_raw(float number)   /* the magic-constant estimate alone */
{
    uint32_t i;
    float y;
    memcpy(&i, &number, sizeof i);
    i = 0x5f3759dfu - (i >> 1);
    memcpy(&y, &i, sizeof y);
    return y;
}

static float q_rsqrt(float number)
{
    float y = q_rsqrt_raw(number);
    return y * (1.5f - 0.5f * number * y * y);   /* one Newton step */
}

static uint32_t load_le32(const unsigned char *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

static Point midpoint(Point a, Point b)
{
    return (Point){ (a.x + b.x) / 2, (a.y + b.y) / 2 };
}

static void raise_gpa_copy(Student s) { s.gpa += 0.10; }
static void raise_gpa(Student *s)     { s->gpa += 0.10; }

static bool student_equal(const Student *a, const Student *b)
{
    return strcmp(a->name, b->name) == 0 && a->id == b->id && a->gpa == b->gpa;
}

/* ===========================================================================
 * 6.1 Structures
 * ========================================================================= */
static void examples_6_1(void)
{
    example("6.1", "The course's Chapter 6 demo");
    demo_structs();
    CHECK(point_distance((Point){ 0, 0 }, (Point){ 3, 4 }) == 5.0, "3-4-5 triangle");
    CHECK(sizeof(((TaggedValue *)0)->as) == sizeof(double), "union is as big as its largest member");

    example("6.2", "Designated initializers fill the rest with zeros");
    Config cfg = { .port = 8080, .name = "server" };
    printf("name %s  port %d  timeout_ms %d  verbose %d  ratio %.1f\n",
           cfg.name, cfg.port, cfg.timeout_ms, (int)cfg.verbose, cfg.ratio);
    Student carol = { .name = "Carol", .id = 1003 };
    int zeros = 0;
    for (size_t k = strlen(carol.name); k < sizeof carol.name; k++) zeros += carol.name[k] == '\0';
    printf("carol: name \"%s\", %d trailing zero bytes in name[32], gpa %.2f\n",
           carol.name, zeros, carol.gpa);
    double d = point_distance((Point){ .y = 4.0, .x = 3.0 }, (Point){ 0 });
    printf("compound literals: distance = %.1f\n", d);
    CHECK(cfg.timeout_ms == 0 && cfg.verbose == false && cfg.ratio == 0.0, "omitted members are zero");
    CHECK(zeros == 32 - 5, "27 trailing zeros");
    CHECK(d == 5.0, "compound literal distance");

    example("6.3", "Dot, arrow and pointers to array elements");
    Student roster[3] = {
        { "Alice", 1001, 3.85 },
        { "Bob",   1002, 3.42 },
        { "Dana",  1004, 3.97 },
    };
    Student *sp = &roster[0];
    printf("sp->id = %d, (*sp).id = %d\n", sp->id, (*sp).id);
    sp->gpa = 3.90;
    (sp + 1)->id = 2002;
    for (size_t k = 0; k < ARRAY_LEN(roster); k++) student_print(&roster[k]);
    CHECK(roster[0].gpa == 3.90 && roster[1].id == 2002, "writes through the pointer land in the array");
    CHECK(sp->id == (*sp).id, "a->m is (*a).m");

    example("6.4", "Filling a fixed-size name safely");
    Student max = { .id = 1005, .gpa = 3.10 };
    /* volatile hides the literal from GCC's compile-time -Wformat-truncation
     * check, which would otherwise (correctly) warn about the truncation. */
    const char *volatile longname = "Maximilian Alexander Featherstonehaugh";
    int want = snprintf(max.name, sizeof max.name, "%s", longname);
    printf("wanted %d chars, stored %zu: \"%s\"%s\n", want, strlen(max.name), max.name,
           (size_t)want >= sizeof max.name ? "  (truncated)" : "");
    const Student *best = &roster[0];
    for (size_t k = 1; k < ARRAY_LEN(roster); k++)
        if (roster[k].gpa > best->gpa) best = &roster[k];
    printf("best gpa: ");
    student_print(best);
    CHECK(want == (int)strlen(longname) && want == 38, "snprintf returns the untruncated length");
    CHECK(strlen(max.name) == 31, "31 chars plus the terminator fill name[32]");
    CHECK(best == &roster[2], "Dana has the best gpa");
}

static void examples_6_1_3(void)
{
    example("6.5", "Assignment copies arrays, not what pointers point to");
    Student a = { "Alice", 1001, 3.85 };
    Student b = a;                       /* copies all 48 bytes' worth of members */
    strcpy(b.name, "Alicia");            /* fits: 6 chars + NUL < 32 */
    printf("a.name = %s, b.name = %s\n", a.name, b.name);
    char buf[16] = "red";
    Tag t1 = { buf, 1 };
    Tag t2 = t1;                         /* shallow: both labels point at buf */
    strcpy(t2.label, "blue");
    t2.count = 2;
    printf("t1 = { %s, %d }, t2 = { %s, %d }, same label pointer: %s\n",
           t1.label, t1.count, t2.label, t2.count, t1.label == t2.label ? "yes" : "no");
    CHECK(strcmp(a.name, "Alice") == 0, "array member was copied, not shared");
    CHECK(strcmp(t1.label, "blue") == 0 && t1.count == 1, "pointer member is shared; int is copied");

    example("6.6", "By value, by pointer, and returning a struct");
    Student bob = { "Bob", 1002, 3.42 };
    raise_gpa_copy(bob);
    printf("after raise_gpa_copy: %.2f\n", bob.gpa);
    raise_gpa(&bob);
    printf("after raise_gpa:      %.2f\n", bob.gpa);
    Point m = midpoint((Point){ 1, 2 }, (Point){ 2, 2 });
    printf("midpoint = (%.1f, %.1f); sizeof(Point) = %zu, sizeof(Student) = %zu\n",
           m.x, m.y, sizeof(Point), sizeof(Student));
    CHECK(fabs(bob.gpa - 3.52) < 1e-12, "only the pointer call changes bob");
    CHECK(m.x == 1.5 && m.y == 2.0, "midpoint");
    CHECK(sizeof(Point) == 16 && sizeof(Student) == 48, "Point fits two registers; Student does not");

    example("6.7", "Comparing structs member by member");
    Student s1, s2;
    memset(s1.name, 0, sizeof s1.name);
    memset(s2.name, 'x', sizeof s2.name);
    strcpy(s1.name, "Bob");
    strcpy(s2.name, "Bob");
    s1.id = s2.id = 1002;
    s1.gpa = s2.gpa = 3.42;
    int name_bytes = memcmp(s1.name, s2.name, sizeof s1.name) == 0;
    printf("student_equal: %s; memcmp of the name arrays: %s\n",
           student_equal(&s1, &s2) ? "equal" : "different", name_bytes ? "equal" : "different");
    printf("s1.name[4] = %d, s2.name[4] = '%c'\n", s1.name[4], s2.name[4]);
    CHECK(student_equal(&s1, &s2) && !name_bytes, "same string, different bytes after the NUL");
}

static void examples_6_1_4(void)
{
    example("6.8", "A chain of self-referential nodes");
    struct Node n3 = { 30, NULL };
    struct Node n2 = { 20, &n3 };
    struct Node n1 = { 10, &n2 };
    int sum = 0, count = 0;
    for (const struct Node *p = &n1; p != NULL; p = p->next) {
        printf("%d%s", p->value, p->next ? " -> " : "\n");
        sum += p->value;
        count++;
    }
    printf("%d nodes, sum %d; sizeof(struct Node) = %zu\n", count, sum, sizeof(struct Node));
    CHECK(sum == 60 && count == 3, "walk the chain");
    CHECK(sizeof(struct Node) == round_up(sizeof(int), _Alignof(struct Node *)) + sizeof(struct Node *),
          "int, padding to pointer alignment, pointer");

    example("6.9", "A flexible array member");
    size_t n = 5;
    size_t bytes = sizeof(Samples) + n * sizeof(double);
    Samples *s = malloc(bytes);
    if (s == NULL) return;
    s->len = n;
    for (size_t k = 0; k < n; k++) s->data[k] = (double)(k * k);
    double total = 0;
    for (size_t k = 0; k < s->len; k++) total += s->data[k];
    printf("sizeof(Samples) = %zu, offsetof data = %zu, malloc(%zu) for %zu samples, sum %.0f\n",
           sizeof(Samples), offsetof(Samples, data), bytes, s->len, total);
    free(s);
    CHECK(sizeof(Samples) == sizeof(size_t) && offsetof(Samples, data) == 8, "FAM adds nothing to sizeof here");
    CHECK(bytes == 48 && total == 30.0, "8 + 5*8 bytes; 0+1+4+9+16");
}

/* ===========================================================================
 * 6.2 Layout
 * ========================================================================= */
static void examples_6_2(void)
{
    example("6.10", "Sizes and alignments of the basic types");
    struct { const char *name; size_t size, align; } t[] = {
        { "char",        sizeof(char),        _Alignof(char) },
        { "short",       sizeof(short),       _Alignof(short) },
        { "int",         sizeof(int),         _Alignof(int) },
        { "long",        sizeof(long),        _Alignof(long) },
        { "float",       sizeof(float),       _Alignof(float) },
        { "double",      sizeof(double),      _Alignof(double) },
        { "long double", sizeof(long double), _Alignof(long double) },
        { "void *",      sizeof(void *),      _Alignof(void *) },
        { "max_align_t", sizeof(max_align_t), _Alignof(max_align_t) },
    };
    printf("type          size  align\n");
    for (size_t k = 0; k < ARRAY_LEN(t); k++) printf("%-12s %5zu %6zu\n", t[k].name, t[k].size, t[k].align);
    int misaligned = 0;
    for (size_t sz = 1; sz <= 100; sz++) {
        void *p = malloc(sz);
        if (p == NULL) return;
        misaligned += (uintptr_t)p % _Alignof(max_align_t) != 0;
        free(p);
    }
    printf("malloc(1..100): %d results not %zu-byte aligned\n", misaligned, _Alignof(max_align_t));
    CHECK(_Alignof(double) == 8 && _Alignof(long double) == 16 && _Alignof(max_align_t) == 16,
          "x86-64 alignments");
    CHECK(sizeof(long double) == 16 && sizeof(max_align_t) == 32, "x86-64 sizes");
    int all_pow2 = 1;
    for (size_t k = 0; k < ARRAY_LEN(t); k++) all_pow2 &= (t[k].align & (t[k].align - 1)) == 0;
    CHECK(all_pow2, "every alignment is a power of two");
    CHECK(misaligned == 0, "malloc returns max_align_t-aligned memory");

    example("6.11", "Which loads straddle a cache line");
    printf("load size  straddling starts in a 64-byte line  aligned starts that straddle\n");
    int ok = 1;
    for (int size = 2; size <= 16; size *= 2) {
        int straddle = 0, aligned_straddle = 0;
        for (int start = 0; start < 64; start++) {
            int crosses = start / 64 != (start + size - 1) / 64;
            straddle += crosses;
            if (start % size == 0) aligned_straddle += crosses;
        }
        printf("%9d  %38d  %28d\n", size, straddle, aligned_straddle);
        ok &= straddle == size - 1 && aligned_straddle == 0;
    }
    CHECK(ok, "size-1 of 64 misaligned starts straddle; aligned starts never do");
}

static void examples_6_2_2(void)
{
    example("6.12", "Layout by hand, checked against offsetof");
    Member padded[]    = { { "a", 1, 1 }, { "b", 8, 8 }, { "c", 1, 1 } };
    Member reordered[] = { { "b", 8, 8 }, { "a", 1, 1 }, { "c", 1, 1 } };
    printf("struct { char a; double b; char c; }   ");
    print_layout(padded, 3);
    printf("struct { double b; char a; char c; }   ");
    print_layout(reordered, 3);
    size_t off[3];
    size_t sz = layout(padded, 3, off, NULL);
    CHECK(sz == sizeof(struct Padded) && off[0] == offsetof(struct Padded, a) &&
          off[1] == offsetof(struct Padded, b) && off[2] == offsetof(struct Padded, c),
          "engine matches the compiler for Padded");
    sz = layout(reordered, 3, off, NULL);
    CHECK(sz == sizeof(struct Reordered) && off[0] == offsetof(struct Reordered, b) &&
          off[1] == offsetof(struct Reordered, a) && off[2] == offsetof(struct Reordered, c),
          "engine matches the compiler for Reordered");
    CHECK(sizeof(struct Padded) == 24 && sizeof(struct Reordered) == 16, "24 vs 16 bytes");

    example("6.13", "The course's Student and TaggedValue");
    printf("Student: size %zu, align %zu; offsets name %zu, id %zu, gpa %zu\n",
           sizeof(Student), _Alignof(Student), offsetof(Student, name),
           offsetof(Student, id), offsetof(Student, gpa));
    size_t pad = offsetof(Student, gpa) - (offsetof(Student, id) + sizeof(int));
    printf("padding between id and gpa: bytes %zu..%zu (%zu bytes)\n",
           offsetof(Student, id) + sizeof(int), offsetof(Student, gpa) - 1, pad);
    Student roster[2];
    printf("array stride: (char *)&roster[1] - (char *)&roster[0] = %td\n",
           (char *)&roster[1] - (char *)&roster[0]);
    printf("TaggedValue: size %zu, align %zu; tag %zu bytes at 0, union %zu bytes at %zu\n",
           sizeof(TaggedValue), _Alignof(TaggedValue), sizeof(ValueTag),
           sizeof(((TaggedValue *)0)->as), offsetof(TaggedValue, as));
    struct Tail { double d; char c; };
    printf("struct { double d; char c; }: size %zu (%zu bytes of tail padding)\n",
           sizeof(struct Tail), sizeof(struct Tail) - offsetof(struct Tail, c) - 1);
    Member student[] = { { "name", 32, 1 }, { "id", 4, 4 }, { "gpa", 8, 8 } };
    CHECK(layout(student, 3, NULL, NULL) == sizeof(Student), "engine agrees on Student");
    Member tv[] = { { "tag", sizeof(ValueTag), _Alignof(ValueTag) }, { "as", 8, 8 } };
    size_t tv_off[2];
    CHECK(layout(tv, 2, tv_off, NULL) == sizeof(TaggedValue) && tv_off[1] == offsetof(TaggedValue, as),
          "engine agrees on TaggedValue");
    CHECK(pad == 4 && offsetof(Student, gpa) % _Alignof(double) == 0 &&
          sizeof(Student) % _Alignof(Student) == 0, "4 padding bytes; aligned; size multiple of 8");
    CHECK((char *)&roster[1] - (char *)&roster[0] == (ptrdiff_t)sizeof(Student), "stride is sizeof");
    CHECK(sizeof(struct Tail) == 16, "tail padding to a multiple of 8");
}

static void examples_6_2_3(void)
{
    example("6.14", "Searching all orders of a struct");
    Member m[5] = { { "tag", 1, 1 }, { "v", 8, 8 }, { "s", 2, 2 }, { "flag", 1, 1 }, { "n", 4, 4 } };
    size_t declared = layout(m, 5, NULL, NULL);
    size_t best = SIZE_MAX, worst = 0;
    int perms = 0, best_count = 0;
    int idx[5];
    for (idx[0] = 0; idx[0] < 5; idx[0]++)
    for (idx[1] = 0; idx[1] < 5; idx[1]++)
    for (idx[2] = 0; idx[2] < 5; idx[2]++)
    for (idx[3] = 0; idx[3] < 5; idx[3]++)
    for (idx[4] = 0; idx[4] < 5; idx[4]++) {
        int used = 0;
        for (int k = 0; k < 5; k++) used |= 1 << idx[k];
        if (used != 31) continue;
        Member p[5];
        for (int k = 0; k < 5; k++) p[k] = m[idx[k]];
        size_t sz = layout(p, 5, NULL, NULL);
        perms++;
        if (sz < best) { best = sz; best_count = 0; }
        if (sz == best) best_count++;
        if (sz > worst) worst = sz;
    }
    printf("declared order { char tag; double v; short s; char flag; int n; }: %zu bytes\n", declared);
    printf("%d orders: smallest %zu bytes (reached by %d orders), largest %zu bytes\n",
           perms, best, best_count, worst);
    printf("sizeof(struct Mixed) = %zu, sizeof(struct MixedBest) = %zu\n",
           sizeof(struct Mixed), sizeof(struct MixedBest));
    CHECK(declared == sizeof(struct Mixed) && declared == 24, "declared order is 24 bytes");
    CHECK(best == sizeof(struct MixedBest) && best == 16, "best order is 16 = 8+4+2+1+1");
    CHECK(perms == 120 && worst == 32 && sizeof(struct MixedWorst) == 32, "5! orders; the worst is 32 bytes");
    /* Hand count: zero padding needs the double at 0 or 8; the other 8 bytes
     * then hold int + short + char + char in 8 padding-free ways: 2 * 8. */
    CHECK(best_count == 16, "16 of the 120 orders reach 16 bytes");

    example("6.15", "Counting padding bytes");
    struct { const char *name; size_t size, members; } p[] = {
        { "Student",     sizeof(Student),          32 + sizeof(int) + sizeof(double) },
        { "TaggedValue", sizeof(TaggedValue),      sizeof(ValueTag) + sizeof(((TaggedValue *)0)->as) },
        { "Padded",      sizeof(struct Padded),    1 + sizeof(double) + 1 },
        { "Reordered",   sizeof(struct Reordered), sizeof(double) + 1 + 1 },
        { "Node",        sizeof(struct Node),      sizeof(int) + sizeof(struct Node *) },
        { "Mixed",       sizeof(struct Mixed),     1 + 8 + 2 + 1 + 4 },
    };
    printf("struct       sizeof  members  padding\n");
    size_t pads[ARRAY_LEN(p)];
    for (size_t k = 0; k < ARRAY_LEN(p); k++) {
        pads[k] = p[k].size - p[k].members;
        printf("%-12s %6zu %8zu %8zu\n", p[k].name, p[k].size, p[k].members, pads[k]);
    }
    CHECK(pads[0] == 4 && pads[1] == 4 && pads[2] == 14 && pads[3] == 6 && pads[4] == 4 && pads[5] == 8,
          "padding counts");
}

/* ===========================================================================
 * 6.3 Enumerations
 * ========================================================================= */
static void examples_6_3(void)
{
    example("6.16", "Enumeration constants are ints");
    enum HttpStatus { HTTP_OK = 200, HTTP_NOT_FOUND = 404, HTTP_TEAPOT = 418 };
    enum Seq { A = 5, B, C = 2, D };
    printf("COLOR_RED %d, COLOR_GREEN %d, COLOR_BLUE %d\n", COLOR_RED, COLOR_GREEN, COLOR_BLUE);
    printf("HTTP_OK %d, HTTP_NOT_FOUND %d, HTTP_TEAPOT %d\n", HTTP_OK, HTTP_NOT_FOUND, HTTP_TEAPOT);
    printf("A %d, B %d, C %d, D %d\n", A, B, C, D);
    printf("sizeof(COLOR_GREEN) = %zu, sizeof(Color) = %zu\n", sizeof(COLOR_GREEN), sizeof(Color));
    Color odd = (Color)7;
    printf("color_name((Color)7) = \"%s\"\n", color_name(odd));
    CHECK(COLOR_RED == 0 && COLOR_GREEN == 1 && COLOR_BLUE == 2, "count from zero");
    CHECK(A == 5 && B == 6 && C == 2 && D == 3, "each unnamed value is previous + 1");
    CHECK(sizeof(COLOR_GREEN) == sizeof(int) && sizeof(Color) == 4, "constants are int; GCC's Color is 4 bytes");
    CHECK(_Generic((Color)0, unsigned int: 1, default: 0) == 1, "GCC: Color is compatible with unsigned int");
    CHECK(strcmp(color_name(odd), "unknown") == 0, "default branch catches out-of-range values");

    example("6.17", "A name table indexed by the enum");
    for (int k = 0; k < SHAPE_COUNT; k++) printf("%d=%s ", k, SHAPE_NAMES[k]);
    printf("\n");
    const char *queries[] = { "square", "triangle", "hexagon" };
    int round_trip = 1;
    for (size_t k = 0; k < ARRAY_LEN(queries); k++) {
        Shape sh = shape_from_name(queries[k]);
        printf("shape_from_name(\"%s\") = %d%s\n", queries[k], (int)sh,
               sh == SHAPE_COUNT ? " (SHAPE_COUNT: not found)" : "");
    }
    for (int k = 0; k < SHAPE_COUNT; k++) round_trip &= shape_from_name(SHAPE_NAMES[k]) == (Shape)k;
    CHECK(round_trip, "name -> enum -> name round trip");
    CHECK(ARRAY_LEN(SHAPE_NAMES) == SHAPE_COUNT && SHAPE_COUNT == 3, "the COUNT sentinel sizes the table");
    CHECK(shape_from_name("hexagon") == SHAPE_COUNT, "unknown name");
}

static void examples_6_3_2(void)
{
    example("6.18", "A traffic-light state machine");
    Light s = LIGHT_RED;
    int total = 0;
    for (int k = 0; k < 4; k++) {
        printf("%s (%d s) -> ", light_name(s), light_seconds(s));
        total += light_seconds(s);
        s = light_next(s);
    }
    printf("%s\ncycle length %d s\n", light_name(s), total);
    CHECK(s == LIGHT_RED && total == 60, "four steps return to red after 30+2+25+3 s");

    example("6.19", "Flags as enum bits and as bit-fields");
    char str[4];
    unsigned p = PERM_READ | PERM_WRITE;
    perm_string(p, str);
    printf("READ|WRITE = %u = %s; can write: %s, can exec: %s\n", p, str,
           (p & PERM_WRITE) ? "yes" : "no", (p & PERM_EXEC) ? "yes" : "no");
    unsigned q = p & ~(unsigned)PERM_WRITE;
    perm_string(q, str);
    printf("clear WRITE -> %u = %s\n", q, str);
    struct PermBits b = { .read = 1, .exec = 1 };
    unsigned level = 33;
    b.level = level;          /* 5-bit unsigned field: 33 mod 32 */
    printf("struct PermBits: sizeof %zu; read %u write %u exec %u level %u\n",
           sizeof b, b.read, b.write, b.exec, b.level);
    CHECK(p == 3 && q == 1, "flag arithmetic");
    CHECK(sizeof b == sizeof(unsigned) && b.level == 33 % 32 && b.exec == 1 && b.write == 0,
          "bit-fields pack into one unsigned; stores wrap modulo 2^width");
}

/* ===========================================================================
 * 6.4 Unions, punning, aliasing
 * ========================================================================= */
static void examples_6_4(void)
{
    example("6.20", "One storage, many views");
    union Number { int i; float f; unsigned char bytes[4]; } u;
    u.i = 0x41424344;
    printf("u.i = 0x%08x -> bytes %02x %02x %02x %02x\n", (unsigned)u.i,
           u.bytes[0], u.bytes[1], u.bytes[2], u.bytes[3]);
    u.f = 1.0f;
    printf("u.f = 1.0f  -> bytes %02x %02x %02x %02x\n", u.bytes[0], u.bytes[1], u.bytes[2], u.bytes[3]);
    union CD { char c; double d; };
    union C5 { char c[5]; int i; };
    union C9 { char c[9]; double d; };
    printf("sizeof: union Number %zu, {char; double} %zu, {char[5]; int} %zu, {char[9]; double} %zu\n",
           sizeof(union Number), sizeof(union CD), sizeof(union C5), sizeof(union C9));
    CHECK(sizeof(union Number) == 4 && sizeof(union CD) == 8, "size of the largest member");
    CHECK(sizeof(union C5) == 8 && sizeof(union C9) == 16, "rounded up to the union's alignment");
    CHECK(u.bytes[3] == 0x3f && u.bytes[2] == 0x80, "1.0f is 0x3f800000, little-endian");

    example("6.21", "Tagged values built by constructor functions");
    TaggedValue vals[] = { tv_int(42), tv_double(3.5), tv_string("hello"), tv_int(-7) };
    double numeric_sum = 0;
    int counts[3] = { 0, 0, 0 };
    for (size_t k = 0; k < ARRAY_LEN(vals); k++) {
        printf("vals[%zu] = ", k);
        tagged_value_print(&vals[k]);
        counts[vals[k].tag]++;
        switch (vals[k].tag) {
        case VALUE_INT:    numeric_sum += vals[k].as.i; break;
        case VALUE_DOUBLE: numeric_sum += vals[k].as.d; break;
        case VALUE_STRING: break;
        }
    }
    printf("%d ints, %d doubles, %d strings; numeric sum %.1f\n",
           counts[VALUE_INT], counts[VALUE_DOUBLE], counts[VALUE_STRING], numeric_sum);
    CHECK(counts[0] == 2 && counts[1] == 1 && counts[2] == 1, "tags counted");
    CHECK(numeric_sum == 42 + 3.5 - 7, "only numeric members summed");
}

static void examples_6_4_2(void)
{
    example("6.22", "An object's bytes, read through unsigned char");
    int x = 0x01020304;
    const unsigned char *px = (const unsigned char *)&x;
    printf("int 0x01020304 in memory: %02x %02x %02x %02x\n", px[0], px[1], px[2], px[3]);
    double one = 1.0;
    const unsigned char *pd = (const unsigned char *)&one;
    printf("double 1.0 in memory:");
    for (size_t k = 0; k < sizeof one; k++) printf(" %02x", pd[k]);
    printf("\n");
    int le = 1;
    for (size_t k = 0; k < sizeof x; k++) le &= px[k] == (((unsigned)x >> (8 * k)) & 0xff);
    uint64_t dbits;
    memcpy(&dbits, &one, sizeof dbits);
    CHECK(le, "little-endian: least significant byte first");
    CHECK(dbits == 0x3ff0000000000000ull && pd[7] == 0x3f && pd[6] == 0xf0, "1.0 = 0x3ff0000000000000");

    example("6.23", "A character store forces a reload");
    int i1 = 0;
    float f1 = 0.0f;
    int r1 = alias(&i1, &f1);
    printf("alias(&i, &f) on distinct objects returns %d\n", r1);
    int y = 0;
    int r2 = alias_char(&y, (unsigned char *)&y);
    printf("alias_char(&y, (unsigned char *)&y) returns %d; y = %d\n", r2, y);
    CHECK(r1 == 1 && f1 == 2.0f, "distinct objects");
    CHECK(r2 == 2 && y == 2, "the byte store changed y's low byte, and the reload saw it");
}

static void examples_6_4_3(void)
{
    example("6.24", "The bits of a float, three legal ways");
    float one = 1.0f;
    uint32_t via_memcpy = float_bits(one);
    union { float f; uint32_t u; } pun = { .f = 1.0f };
    const unsigned char *b = (const unsigned char *)&one;
    printf("bits of 1.0f: memcpy 0x%08x, union 0x%08x, bytes %02x %02x %02x %02x\n",
           (unsigned)via_memcpy, (unsigned)pun.u, b[0], b[1], b[2], b[3]);
    float vals[] = { 1.0f, -2.5f, 0.15625f };
    int decoded_ok = 1;
    for (size_t k = 0; k < ARRAY_LEN(vals); k++) {
        uint32_t u = float_bits(vals[k]);
        unsigned sign = u >> 31, expo = (u >> 23) & 0xff, frac = u & 0x7fffff;
        double value = (sign ? -1.0 : 1.0) * ldexp(1.0 + frac / 8388608.0, (int)expo - 127);
        printf("%9g = 0x%08x: sign %u, exponent %3u (2^%d), fraction 0x%06x -> %g\n",
               (double)vals[k], (unsigned)u, sign, expo, (int)expo - 127, frac, value);
        decoded_ok &= value == (double)vals[k];
    }
    CHECK(via_memcpy == 0x3f800000u && pun.u == via_memcpy && b[3] == 0x3f && b[2] == 0x80,
          "memcpy, union and bytes agree");
    CHECK(decoded_ok, "sign * 1.fraction * 2^(exponent-127) reproduces each value");
    CHECK(float_bits(-2.5f) == 0xc0200000u && float_bits(0.15625f) == 0x3e200000u, "known encodings");

    example("6.25", "The fast inverse square root, done right");
    float worst = 0, worst_raw = 0;
    int samples = 0;
    for (float v = 0.01f; v < 1000.0f; v *= 1.01f) {
        float rel = fabsf(q_rsqrt(v) * sqrtf(v) - 1.0f);
        float raw = fabsf(q_rsqrt_raw(v) * sqrtf(v) - 1.0f);
        if (rel > worst) worst = rel;
        if (raw > worst_raw) worst_raw = raw;
        samples++;
    }
    printf("q_rsqrt(4) = %.6f (exact 0.5), q_rsqrt(2) = %.6f (exact %.6f)\n",
           (double)q_rsqrt(4.0f), (double)q_rsqrt(2.0f), 1 / sqrt(2.0));
    printf("%d samples in [0.01, 1000): max rel error %.5f before Newton, %.5f after one step\n",
           samples, (double)worst_raw, (double)worst);
    CHECK(worst < 0.002f && worst > 0.0017f, "about 0.175%% after one Newton step");
    CHECK(worst_raw < 0.035f && worst_raw > 0.033f, "about 3.4%% from the magic constant alone");
    CHECK(fabs(q_rsqrt(4.0f) - 0.5) < 0.002 * 0.5, "q_rsqrt(4) near 0.5");
}

/* ===========================================================================
 * Exercise answers (checked, not quoted)
 * ========================================================================= */
static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 6.2: positional after designated continues with the next member. */
    Config c = { .port = 80, 5000 };
    printf("6.2: port %d timeout_ms %d\n", c.port, c.timeout_ms);
    CHECK(c.port == 80 && c.timeout_ms == 5000 && c.name == NULL, "Ex 6.2");

    /* 6.3: distance between (1,2) and (4,6). */
    CHECK(point_distance((Point){ 1, 2 }, (Point){ 4, 6 }) == 5.0, "Ex 6.3");

    /* 6.6: snprintf of a 40-char string into 32 bytes. */
    char buf[32];
    const char *volatile forty = "0123456789012345678901234567890123456789";
    int r = snprintf(buf, sizeof buf, "%s", forty);
    printf("6.6: returns %d, strlen %zu\n", r, strlen(buf));
    CHECK(r == 40 && strlen(buf) == 31, "Ex 6.6");

    /* 6.8: bytes copied for a Student argument. */
    CHECK(sizeof(Student) == 48, "Ex 6.8");

    /* 6.11: FAM allocation for 10 samples. */
    CHECK(sizeof(Samples) + 10 * sizeof(double) == 88, "Ex 6.11");

    /* 6.13: struct { char c; short s; }. */
    struct CS { char c; short s; };
    CHECK(sizeof(struct CS) == 4 && _Alignof(struct CS) == 2 && offsetof(struct CS, s) == 2, "Ex 6.13");

    /* 6.14: 16-byte loads at every byte start in a 4096-byte page. */
    int straddles = 0;
    for (int start = 0; start < 4096; start++) straddles += start / 64 != (start + 15) / 64;
    printf("6.14: %d straddling starts\n", straddles);
    CHECK(straddles == 64 * 15, "Ex 6.14");

    /* 6.16: struct { char a; int b; char c; short d; }. */
    struct E16 { char a; int b; char c; short d; };
    CHECK(offsetof(struct E16, b) == 4 && offsetof(struct E16, c) == 8 && offsetof(struct E16, d) == 10 &&
          sizeof(struct E16) == 12, "Ex 6.16");

    /* 6.17 and 6.18. */
    struct IC { int a; char b; };
    struct C3 { char c[3]; };
    struct SC { short s; char c; };
    CHECK(sizeof(struct IC) == 8 && sizeof(struct C3) == 3 && _Alignof(struct C3) == 1 &&
          sizeof(struct SC) == 4, "Ex 6.17/6.18");

    /* 6.20: the third assertion. */
    CHECK(_Alignof(TaggedValue) == 8, "Ex 6.20");

    /* 6.19: char, char, short, int, double (increasing) also reaches 16. */
    struct Inc { char tag; char flag; short s; int n; double v; };
    CHECK(sizeof(struct Inc) == 16, "Ex 6.19");

    /* 6.22: enum { A = 5, B, C = 2, D } is checked in Example 6.16. */

    /* 6.24: parse Color by name, using the course's color_name. */
    int rt = 1;
    for (int k = COLOR_RED; k <= COLOR_BLUE; k++) {
        Color found = (Color)-1;
        for (int j = COLOR_RED; j <= COLOR_BLUE; j++)
            if (strcmp(color_name((Color)j), color_name((Color)k)) == 0) found = (Color)j;
        rt &= found == (Color)k;
    }
    CHECK(rt, "Ex 6.24");

    /* 6.26: READ|EXEC = 5; toggling WRITE with ^ gives 7, toggling again 5. */
    unsigned p = PERM_READ | PERM_EXEC;
    unsigned t = p ^ PERM_WRITE;
    CHECK(p == 5 && t == 7 && (t ^ PERM_WRITE) == 5, "Ex 6.26");

    /* 6.27: a 3-bit unsigned field stores 9 as 1. */
    struct { unsigned f : 3; } bf;
    unsigned nine = 9;
    bf.f = nine;
    CHECK(bf.f == 1, "Ex 6.27");
    struct { int f : 3; } sbf;      /* GCC: plain int bit-fields are signed */
    sbf.f = (int)nine;              /* implementation-defined: GCC keeps the low 3 bits */
    CHECK(sbf.f == 1, "Ex 6.27: signed 3-bit field on GCC");
    sbf.f = (int)(nine - 6);        /* 3 is in range -4..3 */
    CHECK(sbf.f == 3, "Ex 6.27: 3 fits");

    /* 6.28: union sizes are checked in Example 6.20. */

    /* 6.32: on a big-endian machine the byte store hits the high byte. */
    uint32_t big = (1u) | (2u << 24);
    printf("6.32: 0x%08x = %u\n", (unsigned)big, (unsigned)big);
    CHECK(big == 33554433u, "Ex 6.32");

    /* 6.34: load_le32. */
    unsigned char le[4] = { 0x78, 0x56, 0x34, 0x12 };
    CHECK(load_le32(le) == 0x12345678u, "Ex 6.34");
    uint32_t viamem;
    memcpy(&viamem, le, sizeof viamem);
    CHECK(load_le32(le) == viamem, "Ex 6.34: equals a 4-byte load on little-endian");

    /* 6.35: encodings of -0.0f, 2.0f, 0.5f. */
    CHECK(float_bits(-0.0f) == 0x80000000u && float_bits(2.0f) == 0x40000000u &&
          float_bits(0.5f) == 0x3f000000u, "Ex 6.35");

    /* 6.36: q_rsqrt(4v) is exactly q_rsqrt(v) / 2. */
    int exact = 1;
    for (float v = 0.01f; v < 250.0f; v *= 1.37f) exact &= q_rsqrt(4.0f * v) * 2.0f == q_rsqrt(v);
    CHECK(exact, "Ex 6.36: error is periodic in v with period 4");
}

int main(void)
{
    examples_6_1();
    examples_6_1_3();
    examples_6_1_4();
    examples_6_2();
    examples_6_2_2();
    examples_6_2_3();
    examples_6_3();
    examples_6_3_2();
    examples_6_4();
    examples_6_4_2();
    examples_6_4_3();
    exercise_answers();
    return book_finish(6);
}
