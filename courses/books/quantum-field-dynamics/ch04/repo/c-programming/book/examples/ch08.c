/* ============================================================================
 * ch08.c - worked examples for Chapter 8 of the book, "Data Structures".
 *
 * Every number the chapter states is printed here and asserted with CHECK or
 * CHECK_CLOSE. The program includes the course's main.c (renamed main), so
 * the linked list, stack, queue, BST and hash table under test are the
 * course's own code. Built by `make book-check CH=8` with AddressSanitizer
 * and UBSan; nothing here executes undefined behaviour and nothing leaks.
 *
 * Determinism: the only timed experiment (Example 8.23) prints orderings,
 * never timings. The random generator is the xorshift64* of
 * theory_examples.c with the same seed, and Examples 8.14, 8.23 and 8.28
 * draw from it in the same order as THEORY.md's Chapter 8, so they
 * reproduce its numbers (3815 items, BST height 24).
 * ========================================================================== */

#define main course_main
#include "../../main.c"
#undef main

#include "book_check.h"

#include <stdatomic.h>
#include <stdint.h>
#include <threads.h>
#include <time.h>

static const double PI = 3.14159265358979323846;

/* ---------------------------------------------------------------------------
 * Random numbers: xorshift64*. g_rng is THEORY.md's stream; other examples
 * use their own state so they do not disturb it.
 * ------------------------------------------------------------------------- */
static uint64_t rng_step(uint64_t *s)
{
    *s ^= *s >> 12;
    *s ^= *s << 25;
    *s ^= *s >> 27;
    return *s * 2685821657736338717ull;
}
static uint64_t g_rng = 0x9E3779B97F4A7C15ull;
static uint64_t rng_next(void) { return rng_step(&g_rng); }

static double now_seconds(void)
{
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/* Build a list 1, 2, ..., n with the course's list_push_back. */
static ListNode *list_of_range(int n)
{
    ListNode *head = NULL;
    for (int i = 1; i <= n; i++) {
        if (!list_push_back(&head, i)) break;
    }
    return head;
}

/* True if the list holds exactly want[0..n-1]. */
static bool list_equals(const ListNode *p, const int *want, size_t n)
{
    for (size_t i = 0; i < n; i++, p = p->next) {
        if (p == NULL || p->value != want[i]) return false;
    }
    return p == NULL;
}

/* ===========================================================================
 * 8.1 Linked lists
 * ========================================================================= */

/* Example 8.3: a parameter is a copy of the caller's argument. */
static void set_head_by_value(ListNode *head, ListNode *node)
{
    head = node;      /* changes the local copy only */
    (void)head;
}
static void set_head_by_pointer(ListNode **head, ListNode *node)
{
    *head = node;     /* changes the caller's variable */
}

/* Example 8.7: list_push_back's tail walk, instrumented. */
static long g_walk_steps = 0;
static bool push_back_counting(ListNode **head, int value)
{
    ListNode *node = malloc(sizeof *node);
    if (node == NULL) return false;
    node->value = value;
    node->next = NULL;
    if (*head == NULL) {
        *head = node;
    } else {
        ListNode *tail = *head;
        while (tail->next != NULL) {
            tail = tail->next;
            g_walk_steps++;
        }
        tail->next = node;
    }
    return true;
}

/* A list that also remembers its last node: O(1) push_back. */
typedef struct {
    ListNode *head;
    ListNode *tail;
} TailList;

static bool tail_push_back(TailList *l, int value)
{
    ListNode *node = malloc(sizeof *node);
    if (node == NULL) return false;
    node->value = value;
    node->next = NULL;
    if (l->tail == NULL) l->head = node;
    else l->tail->next = node;
    l->tail = node;
    return true;
}

/* Example 8.8: glibc's chunk size for malloc(n) on 64-bit (see Chapter 7). */
static size_t glibc_chunk(size_t n)
{
    size_t c = (n + 8 + 15) & ~(size_t)15;
    return c < 32 ? 32 : c;
}

static void sub_8_1(void)
{
    example("8.1", "The ListNode layout");
    printf("sizeof(int) = %zu, sizeof(ListNode *) = %zu\n", sizeof(int), sizeof(ListNode *));
    printf("offsetof(ListNode, value) = %zu, offsetof(ListNode, next) = %zu\n",
           offsetof(ListNode, value), offsetof(ListNode, next));
    printf("sizeof(ListNode) = %zu (%zu bytes of padding)\n", sizeof(ListNode),
           sizeof(ListNode) - sizeof(int) - sizeof(ListNode *));
    CHECK(sizeof(int) == 4 && sizeof(ListNode *) == 8, "LP64 sizes");
    CHECK(offsetof(ListNode, value) == 0, "first member at offset 0 (6.7.2.1p15)");
    CHECK(offsetof(ListNode, next) == _Alignof(ListNode *), "next aligned to 8");
    CHECK(sizeof(ListNode) == 16, "ListNode is 16 bytes");

    example("8.2", "Building the course list");
    ListNode *list = NULL;
    list_push_back(&list, 10);
    list_push_back(&list, 20);
    list_push_back(&list, 30);
    list_push_front(&list, 5);
    printf("list    : ");
    list_print(list);
    printf("  (length %zu)\n", list_length(list));
    printf("find 20 : %s\n", list_find(list, 20) ? "found" : "not found");
    printf("find 99 : %s\n", list_find(list, 99) ? "found" : "not found");
    const int want2[] = { 5, 10, 20, 30 };
    CHECK(list_equals(list, want2, 4) && list_length(list) == 4, "5 10 20 30");
    CHECK(list_find(list, 20) == list->next->next, "find returns the node itself");
    CHECK(list_find(list, 99) == NULL, "missing value gives NULL");
    list_free(&list);

    example("8.3", "Why the head is passed as ListNode **");
    ListNode *head = NULL;
    ListNode *node = malloc(sizeof *node);
    if (node == NULL) { CHECK(false, "malloc"); return; }
    node->value = 7;
    node->next = NULL;
    set_head_by_value(head, node);
    printf("after set_head_by_value(head, node)   : head is %s\n", head ? "the node" : "NULL");
    CHECK(head == NULL, "by value: caller's head unchanged");
    set_head_by_pointer(&head, node);
    printf("after set_head_by_pointer(&head, node): head is %s, ", head ? "the node" : "NULL");
    list_print(head);
    printf("\n");
    CHECK(head == node, "by pointer: caller's head changed");
    list_free(&head);
    CHECK(head == NULL, "list_free NULLs the head");

    example("8.4", "Deleting with a pointer-to-pointer cursor");
    list = list_of_range(5);
    printf("start      : ");
    list_print(list);
    printf("\n");
    const int dels[] = { 1, 3, 5, 9 };
    const char *where[] = { "head", "middle", "tail", "missing" };
    bool results[4];
    for (int i = 0; i < 4; i++) {
        results[i] = list_delete(&list, dels[i]);
        printf("delete %d (%-7s) -> %-5s : ", dels[i], where[i], results[i] ? "true" : "false");
        list_print(list);
        printf("\n");
    }
    const int want4[] = { 2, 4 };
    CHECK(results[0] && results[1] && results[2] && !results[3], "three deletions, one miss");
    CHECK(list_equals(list, want4, 2), "2 4 left");
    list_free(&list);

    example("8.5", "Reversing in place");
    list = list_of_range(5);
    list_reverse(&list);
    printf("reverse(1..5)          : ");
    list_print(list);
    printf("\n");
    const int want5[] = { 5, 4, 3, 2, 1 };
    const int fwd5[] = { 1, 2, 3, 4, 5 };
    CHECK(list_equals(list, want5, 5), "5 4 3 2 1");
    list_reverse(&list);
    bool twice = list_equals(list, fwd5, 5);
    printf("reverse(reverse(1..5)) : ");
    list_print(list);
    printf("\n");
    CHECK(twice, "reverse is its own inverse");
    list_free(&list);
    ListNode *empty = NULL;
    list_reverse(&empty);
    ListNode *one = list_of_range(1);
    ListNode *one_before = one;
    list_reverse(&one);
    printf("reverse(empty) : ");
    list_print(empty);
    printf("   reverse(1) : ");
    list_print(one);
    printf("\n");
    CHECK(empty == NULL && one == one_before && one->next == NULL, "edge cases");
    list_free(&one);

    example("8.6", "Freeing a long list");
    list = list_of_range(1000);
    printf("built %zu nodes; ", list_length(list));
    CHECK(list_length(list) == 1000, "1000 nodes");
    list_free(&list);
    printf("after list_free: head %s, length %zu\n", list == NULL ? "NULL" : "not NULL", list_length(list));
    CHECK(list == NULL && list_length(list) == 0, "freed and NULLed");

    example("8.7", "Counting the steps of push_back");
    for (int n = 10; n <= 1000; n *= 10) {
        ListNode *l = NULL;
        g_walk_steps = 0;
        for (int i = 0; i < n; i++) push_back_counting(&l, i);
        TailList t = { NULL, NULL };
        for (int i = 0; i < n; i++) tail_push_back(&t, i);
        long formula = (long)(n - 1) * (n - 2) / 2;
        printf("n = %4d: list_push_back walks %6ld steps ((n-1)(n-2)/2 = %6ld); with a tail pointer 0\n",
               n, g_walk_steps, formula);
        CHECK(g_walk_steps == formula, "walk steps (n-1)(n-2)/2 for n=%d", n);
        int want_last = n - 1;
        CHECK(t.tail != NULL && t.tail->value == want_last && list_length(t.head) == (size_t)n,
              "tail list built");
        list_free(&l);
        list_free(&t.head);
    }

    example("8.8", "What one element costs in memory");
    const size_t req[] = { 1, 16, 24, 25, 100, 1000 };
    const size_t want_chunk[] = { 32, 32, 32, 48, 112, 1008 };
    printf("malloc(n) chunk on 64-bit glibc:");
    for (int i = 0; i < 6; i++) {
        printf(" %zu->%zu", req[i], glibc_chunk(req[i]));
        CHECK(glibc_chunk(req[i]) == want_chunk[i], "chunk for %zu", req[i]);
    }
    printf("\n");
    size_t node_chunk = glibc_chunk(sizeof(ListNode));
    printf("bytes per int: array %zu, ListNode %zu, ListNode from its own malloc %zu (%zux the array)\n",
           sizeof(int), sizeof(ListNode), node_chunk, node_chunk / sizeof(int));
    CHECK(node_chunk == 32 && node_chunk / sizeof(int) == 8, "32-byte chunk, 8x");
}

/* ===========================================================================
 * 8.2 Stacks and queues
 * ========================================================================= */

/* Example 8.11: bracket matching with the course Stack. Returns -1 if the
 * string is balanced, else the index of the first offending character (or
 * the length, if an opener was never closed). */
static long check_brackets(const char *s, const char **why)
{
    Stack st;
    stack_init(&st);
    for (size_t i = 0; s[i] != '\0'; i++) {
        char c = s[i];
        if (c == '(' || c == '[' || c == '{') {
            if (!stack_push(&st, c)) { *why = "too deeply nested"; return (long)i; }
        } else if (c == ')' || c == ']' || c == '}') {
            int open;
            if (!stack_pop(&st, &open)) { *why = "closer with no opener"; return (long)i; }
            char want = (c == ')') ? '(' : (c == ']') ? '[' : '{';
            if (open != want) { *why = "wrong closer"; return (long)i; }
        }
    }
    if (!stack_is_empty(&st)) { *why = "opener never closed"; return (long)strlen(s); }
    *why = "balanced";
    return -1;
}

static void print_queue_slots(const Queue *q)
{
    printf("slots [");
    for (size_t i = 0; i < QUEUE_CAPACITY; i++) {
        /* slot i is live if its distance from head (mod CAP) is < size */
        size_t dist = (i + QUEUE_CAPACITY - q->head) % QUEUE_CAPACITY;
        if (dist < q->size) printf("%s%d", i ? " " : "", q->items[i]);
        else printf("%s.", i ? " " : "");
    }
    printf("]  head %zu  size %zu\n", q->head, q->size);
}

/* Free-running ring of THEORY.md (Example 8.16 and 8.18). */
enum { RING_CAP = 8 };
typedef struct {
    double buf[RING_CAP];
    uint32_t head, tail;
} Ring;
static void ring_push(Ring *r, double x) { r->buf[r->tail++ & (RING_CAP - 1)] = x; }
static double ring_at(const Ring *r, uint32_t age) /* 0 = newest */
{
    return r->buf[(r->tail - 1 - age) & (RING_CAP - 1)];
}

/* Example 8.17: a lock-free single-producer, single-consumer ring. */
enum { SPSC_CAP = 64 };
typedef struct {
    int buf[SPSC_CAP];
    _Atomic uint32_t head;   /* written only by the consumer */
    _Atomic uint32_t tail;   /* written only by the producer */
} SpscRing;

static bool spsc_push(SpscRing *r, int x)
{
    uint32_t t = atomic_load_explicit(&r->tail, memory_order_relaxed);
    uint32_t h = atomic_load_explicit(&r->head, memory_order_acquire);
    if (t - h == SPSC_CAP) return false;                  /* full */
    r->buf[t & (SPSC_CAP - 1)] = x;
    atomic_store_explicit(&r->tail, t + 1, memory_order_release);
    return true;
}

static bool spsc_pop(SpscRing *r, int *out)
{
    uint32_t h = atomic_load_explicit(&r->head, memory_order_relaxed);
    uint32_t t = atomic_load_explicit(&r->tail, memory_order_acquire);
    if (t == h) return false;                             /* empty */
    *out = r->buf[h & (SPSC_CAP - 1)];
    atomic_store_explicit(&r->head, h + 1, memory_order_release);
    return true;
}

enum { SPSC_N = 200000 };
static int spsc_producer(void *arg)
{
    SpscRing *r = arg;
    for (int i = 1; i <= SPSC_N; i++) {
        while (!spsc_push(r, i)) thrd_yield();
    }
    return 0;
}

static void sub_8_2(void)
{
    example("8.9", "The course stack");
    demo_stack();
    Stack s;
    stack_init(&s);
    for (int i = 1; i <= 4; i++) stack_push(&s, i * 11);
    int v = 0, popped[4];
    bool pk = stack_peek(&s, &v);
    CHECK(pk && v == 44 && s.top == 4, "peek 44 leaves 4 items");
    for (int i = 0; i < 4; i++) stack_pop(&s, &popped[i]);
    CHECK(popped[0] == 44 && popped[1] == 33 && popped[2] == 22 && popped[3] == 11, "LIFO order");

    example("8.10", "Overflow and underflow as return values");
    stack_init(&s);
    int ok = 0;
    bool last = true;
    for (int i = 1; i <= STACK_CAPACITY + 1; i++) {
        last = stack_push(&s, i);
        if (last) ok++;
    }
    printf("pushes accepted: %d of %d (capacity %d); push %d returned %s\n",
           ok, STACK_CAPACITY + 1, STACK_CAPACITY, STACK_CAPACITY + 1, last ? "true" : "false");
    CHECK(ok == STACK_CAPACITY && !last, "16 accepted, 17th refused");
    int top = 0;
    stack_peek(&s, &top);
    while (stack_pop(&s, &v)) { }
    int sentinel = -12345;
    bool p2 = stack_pop(&s, &sentinel);
    bool k2 = stack_peek(&s, &sentinel);
    printf("top was %d; after emptying: pop %s, peek %s, out-parameter untouched (%d)\n",
           top, p2 ? "true" : "false", k2 ? "true" : "false", sentinel);
    CHECK(top == 16 && !p2 && !k2 && sentinel == -12345, "underflow reported, out untouched");

    example("8.11", "Matching brackets with a stack");
    const char *tests[] = { "(a[i] + b) * {c - d}", "([)]", "((x)", "x)", "" };
    long want_pos[] = { -1, 2, 4, 1, -1 };
    for (int i = 0; i < 5; i++) {
        const char *why;
        long pos = check_brackets(tests[i], &why);
        if (pos < 0) printf("%-22s balanced\n", tests[i][0] ? tests[i] : "(empty)");
        else printf("%-22s %s at index %ld\n", tests[i], why, pos);
        CHECK(pos == want_pos[i], "bracket test %d", i);
    }
    {
        const char *why;
        CHECK(check_brackets("((x)", &why) == (long)strlen("((x)"), "unclosed opener reports the length");
    }

    example("8.12", "The course queue and its wrapped slots");
    demo_queue();
    Queue q;
    queue_init(&q);
    for (int i = 1; i <= 6; i++) queue_enqueue(&q, i);
    printf("enqueue 1..6   : ");
    print_queue_slots(&q);
    for (int i = 0; i < 4; i++) queue_dequeue(&q, &v);
    printf("dequeue 4      : ");
    print_queue_slots(&q);
    for (int i = 7; i <= 11; i++) queue_enqueue(&q, i);
    printf("enqueue 7..11  : ");
    print_queue_slots(&q);
    printf("dequeue order  :");
    int expect = 5;
    bool order_ok = true;
    while (queue_dequeue(&q, &v)) {
        printf(" %d", v);
        order_ok &= (v == expect++);
    }
    printf("\n");
    CHECK(order_ok && expect == 12, "5..11 in FIFO order across the wrap");

    example("8.13", "Why the queue stores size, not tail");
    Queue e, f;
    queue_init(&e);
    queue_init(&f);
    e.head = 3;
    f.head = 3;
    for (int i = 0; i < QUEUE_CAPACITY; i++) queue_enqueue(&f, i);
    size_t tail_e = (e.head + e.size) % QUEUE_CAPACITY, tail_f = (f.head + f.size) % QUEUE_CAPACITY;
    printf("empty queue: head %zu size %zu -> tail %zu\n", e.head, e.size, tail_e);
    printf("full queue : head %zu size %zu -> tail %zu\n", f.head, f.size, tail_f);
    CHECK(tail_e == tail_f && queue_is_empty(&e) && queue_is_full(&f), "same head/tail, different states");

    example("8.14", "Thousands of wraparounds");
    queue_init(&q);
    int next_in = 0, next_out = 0;
    bool fifo = true;
    for (int round = 0; round < 1000; round++) {
        int burst = 1 + (int)(rng_next() % QUEUE_CAPACITY);
        for (int i = 0; i < burst && queue_enqueue(&q, next_in); i++) next_in++;
        int drain = 1 + (int)(rng_next() % QUEUE_CAPACITY);
        for (int i = 0; i < drain && queue_dequeue(&q, &v); i++) fifo &= (v == next_out++);
    }
    printf("course Queue: %d items through an 8-slot ring, head now %zu, %d full laps\n",
           next_out, q.head, next_out / QUEUE_CAPACITY);
    CHECK(fifo && next_out == 3815, "3815 items in FIFO order");
    CHECK(q.head == (size_t)next_out % QUEUE_CAPACITY && q.head == 7, "head = items mod 8 = 7");
    CHECK(next_out / QUEUE_CAPACITY == 476, "476 laps");

    example("8.15", "Masking instead of dividing");
    bool mask8 = true, mask10 = true;
    uint32_t first_bad = 0;
    for (uint32_t i = 0; i < (1u << 20); i++) {
        mask8 &= (i % 8 == (i & 7));
        if (mask10 && i % 10 != (i & 9)) first_bad = i;
        mask10 &= (i % 10 == (i & 9));
    }
    printf("i %% 8 == (i & 7) for all i < 2^20: %s\n", mask8 ? "yes" : "no");
    printf("i %% 10 == (i & 9) for all i < 2^20: %s (first failure at i = %u)\n",
           mask10 ? "yes" : "no", first_bad);
    CHECK(mask8 && !mask10 && first_bad == 2, "mask works only for powers of two");
    int neg = -1;
    printf("-1 %% 8 = %d, (unsigned)-1 %% 8 = %u, (unsigned)-1 & 7 = %u\n",
           neg % 8, (unsigned)neg % 8u, (unsigned)neg & 7u);
    CHECK(neg % 8 == -1 && (unsigned)neg % 8u == 7 && ((unsigned)neg & 7u) == 7, "signed remainder");

    example("8.16", "Free-running counters across the 2^32 wrap");
    {
        uint32_t head = UINT32_MAX - 3, tail = UINT32_MAX - 3;
        int buf[RING_CAP];
        bool sizes_ok = true;
        for (int i = 0; i < 64; i++) {
            if ((uint32_t)(tail - head) == RING_CAP) head++;   /* drop the oldest */
            buf[tail++ & (RING_CAP - 1)] = i;
            uint32_t size = tail - head;
            sizes_ok &= (size == (uint32_t)(i + 1 < RING_CAP ? i + 1 : RING_CAP));
        }
        bool contents = true;
        for (uint32_t c = head; c != tail; c++) contents &= (buf[c & (RING_CAP - 1)] == (int)(56 + (c - head)));
        printf("start %u; after 64 pushes: head %u, tail %u, size = tail - head = %u\n",
               UINT32_MAX - 3, head, tail, tail - head);
        printf("window holds pushes 56..63: %s\n", contents ? "yes" : "no");
        CHECK(tail == 60 && head == 52 && tail - head == 8, "tail 60, head 52");
        CHECK(sizes_ok && contents, "size exact at every step; contents exact");
        uint32_t c1 = UINT32_MAX, c2 = c1 + 1;
        printf("capacity 10: counter %u -> slot %u, counter %u -> slot %u (should be %u)\n",
               c1, c1 % 10, c2, c2 % 10, (c1 % 10 + 1) % 10);
        CHECK(c1 % 10 == 5 && c2 % 10 == 0, "jump at the wrap for capacity 10");
        CHECK((uint64_t)1 << 32 == 4294967296ull && 4294967296ull % 10 == 6, "2^32 mod 10 = 6");
    }

    example("8.17", "A lock-free single-producer, single-consumer ring");
    {
        static SpscRing r;   /* zero-initialized: head = tail = 0 */
        atomic_init(&r.head, 0);
        atomic_init(&r.tail, 0);
        thrd_t th;
        if (thrd_create(&th, spsc_producer, &r) != thrd_success) {
            CHECK(false, "thrd_create");
            return;
        }
        long long sum = 0;
        int expect_v = 1;
        bool in_order = true;
        for (int k = 0; k < SPSC_N; k++) {
            int x;
            while (!spsc_pop(&r, &x)) thrd_yield();
            in_order &= (x == expect_v++);
            sum += x;
        }
        thrd_join(th, NULL);
        long long want = (long long)SPSC_N * (SPSC_N + 1) / 2;
        printf("%d values through a %d-slot ring: sum %lld (n(n+1)/2 = %lld), order preserved: %s\n",
               SPSC_N, SPSC_CAP, sum, want, in_order ? "yes" : "no");
        CHECK(sum == want && in_order, "SPSC ring delivers every value in order");
    }

    example("8.18", "An 8-tap moving average on a ring");
    {
        Ring r = { .head = UINT32_MAX - 3, .tail = UINT32_MAX - 3 };
        double window = 0, max_err = 0, tone_resid = 0;
        for (int i = 0; i < 64; i++) {
            double x = (i < 32) ? (double)(i % 5) : cos(2 * PI * i / RING_CAP); /* then fs/8 tone */
            if ((uint32_t)(r.tail - r.head) == RING_CAP) {
                window -= r.buf[r.head++ & (RING_CAP - 1)];
            }
            ring_push(&r, x);
            window += x;
            if (r.tail - r.head == RING_CAP) {
                double direct = 0;
                for (uint32_t k = 0; k < RING_CAP; k++) direct += ring_at(&r, k);
                max_err = fmax(max_err, fabs(window - direct));
                if (i >= 32 + RING_CAP - 1) tone_resid = fmax(tone_resid, fabs(window / RING_CAP));
            }
        }
        printf("ring tail wrapped to %u; running-sum vs direct max err %.2e\n", (unsigned)r.tail, max_err);
        printf("8-tap moving average of a fs/8 cosine: max |y| = %.2e (a spectral zero)\n", tone_resid);
        CHECK(r.tail == 60 && max_err < 1e-14, "running sum agrees to rounding");
        CHECK(tone_resid < 1e-14, "fs/8 is nulled");
        /* Steady-state response to other frequencies, from a direct 8-tap sum. */
        const int divs[] = { 4, 16 };
        for (int d = 0; d < 2; d++) {
            double f = 1.0 / divs[d];                    /* cycles per sample */
            double ymax = 0;
            for (int n = RING_CAP - 1; n < 200; n++) {
                double y = 0;
                for (int k = 0; k < RING_CAP; k++) y += cos(2 * PI * f * (n - k));
                ymax = fmax(ymax, fabs(y / RING_CAP));
            }
            double gain = fabs(sin(PI * f * RING_CAP) / (RING_CAP * sin(PI * f)));
            printf("f = fs/%-2d: |H| = %.4f, max |y| = %.4f\n", divs[d], gain, ymax);
            if (divs[d] == 4) CHECK(gain < 1e-15 && ymax < 1e-14, "fs/4 is a zero too");
            else {
                CHECK_CLOSE(gain, 0.6407, 1e-4, "|H(fs/16)|");
                CHECK_CLOSE(ymax, gain * cos(PI / 16), 1e-12, "samples miss the peak by pi/16");
            }
        }
    }

    example("8.19", "Integer integrators that overflow on purpose");
    {
        enum { M = 100000, W = 8 };
        uint64_t s = 12345;
        uint32_t integ = 0, hist[W] = { 0 };   /* integrator values, delayed by W */
        uint32_t xs[W] = { 0 };                /* last W inputs, for the direct sum */
        long wraps = 0, mismatches = 0;
        for (int n = 0; n < M; n++) {
            uint32_t x = (uint32_t)(rng_step(&s) >> 40);   /* 24-bit samples */
            uint32_t before = integ;
            integ += x;                                    /* wraps mod 2^32 */
            if (integ < before) wraps++;
            uint32_t comb = integ - hist[n % W];           /* y[n] = I[n] - I[n-W] */
            hist[n % W] = integ;
            xs[n % W] = x;
            uint64_t direct = 0;
            for (int k = 0; k < W; k++) direct += xs[k];
            if (comb != direct) mismatches++;
        }
        printf("%d samples < 2^24: integrator wrapped %ld times; comb output vs direct sum: %ld mismatches\n",
               M, wraps, mismatches);
        CHECK(wraps > 100 && mismatches == 0, "modular integrator gives exact window sums");
    }
}

/* ===========================================================================
 * 8.3 Caches
 * ========================================================================= */

static double time_sum_array(const int *a, size_t n, long *out)
{
    double best = 1e9;
    for (int rep = 0; rep < 3; rep++) {
        double t0 = now_seconds();
        long s = 0;
        for (size_t i = 0; i < n; i++) s += a[i];
        double dt = now_seconds() - t0;
        if (dt < best) best = dt;
        *out = s;
    }
    return best;
}

static double time_sum_list(const ListNode *head, long *out)
{
    double best = 1e9;
    for (int rep = 0; rep < 3; rep++) {
        double t0 = now_seconds();
        long s = 0;
        for (const ListNode *p = head; p != NULL; p = p->next) s += p->value;
        double dt = now_seconds() - t0;
        if (dt < best) best = dt;
        *out = s;
    }
    return best;
}

/* Example 8.22: enumerate every sequence of random choices for n = 3. */
static int perm_index3(const int *a)   /* rank of a permutation of {0,1,2} */
{
    static const int perms[6][3] = { {0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0} };
    for (int p = 0; p < 6; p++)
        if (a[0] == perms[p][0] && a[1] == perms[p][1] && a[2] == perms[p][2]) return p;
    return -1;
}

/* Example 8.25: an intrusive list. */
typedef struct Link { struct Link *next; } Link;
typedef struct {
    int id;
    char name[16];
    Link link;          /* the list lives inside the object */
} Task;
#define CONTAINER_OF(ptr, type, member) \
    ((type *)(void *)((char *)(ptr) - offsetof(type, member)))

/* Example 8.26: a list whose links are 32-bit indices into one array. */
typedef struct {
    int32_t value;
    uint32_t next;      /* index of the next node; NIL ends the list */
} IdxNode;
#define NIL UINT32_MAX

typedef struct {
    double x, y, z;
    int id;
    bool alive;
} ParticleAoS;

static void sub_8_3(void)
{
    example("8.20", "Values per cache line");
    const size_t LINE = 64, NN = (size_t)1 << 22;
    size_t per_arr = LINE / sizeof(int), per_node = LINE / sizeof(ListNode),
           per_chunk = LINE / glibc_chunk(sizeof(ListNode));
    printf("per 64-byte line: %zu ints in an array, %zu ListNodes in a pool, %zu ListNodes malloc'd one by one\n",
           per_arr, per_node, per_chunk);
    printf("lines touched to sum 2^22 values: %zu, %zu, %zu\n", NN / per_arr, NN / per_node, NN / per_chunk);
    CHECK(per_arr == 16 && per_node == 4 && per_chunk == 2, "16, 4, 2 per line");
    CHECK(NN / per_arr == 262144 && NN / per_node == 1048576 && NN / per_chunk == 2097152, "lines touched");

    example("8.21", "Little's law for a pointer chase");
    {
        double latency_ns = 100.0, ghz = 3.0;
        double chase = latency_ns / 1.0;                 /* one load in flight */
        double stream = latency_ns / 10.0 / 16.0;        /* 10 lines in flight, 16 ints per line */
        printf("latency %.0f ns = %.0f cycles at %.0f GHz\n", latency_ns, latency_ns * ghz, ghz);
        printf("pointer chase, 1 miss in flight : %.3f ns per element\n", chase);
        printf("array stream, 10 lines in flight: %.3f ns per element (%.0fx faster)\n", stream, chase / stream);
        CHECK_CLOSE(stream, 0.625, 1e-12, "100/10/16");
        CHECK_CLOSE(chase / stream, 160.0, 1e-12, "ratio 160");
    }

    example("8.22", "Fisher-Yates against the naive shuffle");
    {
        int fy[6] = { 0 }, naive[6] = { 0 };
        /* Fisher-Yates for n = 3: i = 2 picks j in 0..2, i = 1 picks j in 0..1. */
        for (int j2 = 0; j2 < 3; j2++)
            for (int j1 = 0; j1 < 2; j1++) {
                int a[3] = { 0, 1, 2 }, t;
                t = a[2]; a[2] = a[j2]; a[j2] = t;
                t = a[1]; a[1] = a[j1]; a[j1] = t;
                fy[perm_index3(a)]++;
            }
        /* Naive: every i picks j in 0..2: 27 equally likely paths. */
        for (int j0 = 0; j0 < 3; j0++)
            for (int j1 = 0; j1 < 3; j1++)
                for (int j2 = 0; j2 < 3; j2++) {
                    int a[3] = { 0, 1, 2 }, t;
                    t = a[0]; a[0] = a[j0]; a[j0] = t;
                    t = a[1]; a[1] = a[j1]; a[j1] = t;
                    t = a[2]; a[2] = a[j2]; a[j2] = t;
                    naive[perm_index3(a)]++;
                }
        printf("permutation     012 021 102 120 201 210\n");
        printf("Fisher-Yates   ");
        for (int p = 0; p < 6; p++) printf(" %3d", fy[p]);
        printf("   (of 6 paths)\n");
        printf("naive swap-any ");
        for (int p = 0; p < 6; p++) printf(" %3d", naive[p]);
        printf("   (of 27 paths)\n");
        bool uniform = true;
        for (int p = 0; p < 6; p++) uniform &= (fy[p] == 1);
        const int want_naive[6] = { 4, 5, 5, 5, 4, 4 };
        bool naive_ok = true;
        for (int p = 0; p < 6; p++) naive_ok &= (naive[p] == want_naive[p]);
        CHECK(uniform, "Fisher-Yates is uniform");
        CHECK(naive_ok, "naive shuffle counts 4 5 5 5 4 4");
    }

    example("8.23", "Array, list in order, list shuffled");
    {
        enum { N = 1 << 22 };
        int *arr = malloc(N * sizeof *arr);
        ListNode *pool = malloc(N * sizeof *pool);
        uint32_t *perm = malloc(N * sizeof *perm);
        if (!arr || !pool || !perm) { CHECK(false, "malloc benchmark"); free(arr); free(pool); free(perm); return; }
        for (uint32_t i = 0; i < N; i++) { arr[i] = (int)(i & 1023); pool[i].value = arr[i]; perm[i] = i; }
        for (uint32_t i = 0; i + 1 < N; i++) pool[i].next = &pool[i + 1];
        pool[N - 1].next = NULL;
        long s_arr, s_seq, s_rnd;
        double t_arr = time_sum_array(arr, N, &s_arr);
        double t_seq = time_sum_list(pool, &s_seq);
        for (uint32_t i = N - 1; i > 0; i--) {                 /* Fisher-Yates */
            uint32_t j = (uint32_t)(rng_next() % (i + 1));
            uint32_t t = perm[i]; perm[i] = perm[j]; perm[j] = t;
        }
        for (uint32_t i = 0; i + 1 < N; i++) pool[perm[i]].next = &pool[perm[i + 1]];
        pool[perm[N - 1]].next = NULL;
        double t_rnd = time_sum_list(&pool[perm[0]], &s_rnd);
        /* The shuffle is a permutation: every index appears exactly once. */
        unsigned char *seen = calloc(N, 1);
        bool is_perm = seen != NULL;
        for (uint32_t i = 0; is_perm && i < N; i++) {
            if (seen[perm[i]]) is_perm = false;
            seen[perm[i]] = 1;
        }
        free(seen);
        long want = (long)(N / 1024) * (1023L * 1024 / 2);
        printf("sum of 2^22 ints: array %ld, list in order %ld, list shuffled %ld\n", s_arr, s_seq, s_rnd);
        printf("the shuffle is a permutation of 0..2^22-1: %s\n", is_perm ? "yes" : "no");
        printf("list shuffled slower than list in order: %s\n", t_rnd > t_seq ? "yes" : "no");
        printf("list shuffled more than 3x slower than the array: %s\n", t_rnd > 3 * t_arr ? "yes" : "no");
        CHECK(s_arr == want && s_seq == want && s_rnd == want, "sum = 4096 * 523776");
        CHECK(want == 2145386496L, "2145386496");
        CHECK(is_perm, "permutation");
        CHECK(t_rnd > t_seq, "shuffled slower than in order");
        CHECK(t_rnd > 3 * t_arr, "shuffled > 3x array");
        free(arr); free(pool); free(perm);
    }

    example("8.24", "Array of structures against structure of arrays");
    {
        size_t aos = sizeof(ParticleAoS), n = 1000;
        size_t fields = 3 * sizeof(double) + sizeof(int) + sizeof(bool);
        printf("sizeof(ParticleAoS) = %zu (%zu bytes of fields, %zu of padding)\n", aos, fields, aos - fields);
        printf("bytes streamed to sum x over %zu particles: AoS %zu, SoA %zu\n", n, n * aos, n * sizeof(double));
        CHECK(aos == 32 && fields == 29, "32-byte struct, 3 bytes padding");
        CHECK(n * aos / (n * sizeof(double)) == 4, "AoS streams 4x the bytes");
    }

    example("8.25", "An intrusive list and container_of");
    {
        Task tasks[3] = { { 1, "parse", { NULL } }, { 2, "compile", { NULL } }, { 3, "link", { NULL } } };
        Link *head = NULL;
        for (int i = 2; i >= 0; i--) {          /* push_front 3, 2, 1 */
            tasks[i].link.next = head;
            head = &tasks[i].link;
        }
        printf("offsetof(Task, link) = %zu\n", offsetof(Task, link));
        printf("walk:");
        int ids = 0;
        for (Link *l = head; l != NULL; l = l->next) {
            Task *t = CONTAINER_OF(l, Task, link);
            printf(" %d:%s", t->id, t->name);
            ids = ids * 10 + t->id;
        }
        printf("\n");
        CHECK(offsetof(Task, link) == 24, "4 + 16 rounded up to 8");
        CHECK(ids == 123 && CONTAINER_OF(&tasks[1].link, Task, link) == &tasks[1], "container_of");
    }

    example("8.26", "A list linked by indices");
    {
        enum { P = 1000 };
        IdxNode *pool = malloc(P * sizeof *pool);
        if (pool == NULL) { CHECK(false, "malloc"); return; }
        /* Link the nodes in the order 0, 2, 4, ..., 998, 1, 3, ..., 999. */
        uint32_t head = 0, prev = NIL;
        for (int pass = 0; pass < 2; pass++)
            for (uint32_t i = (uint32_t)pass; i < P; i += 2) {
                pool[i].value = (int32_t)i;
                pool[i].next = NIL;
                if (prev != NIL) pool[prev].next = i;
                prev = i;
            }
        long sum = 0;
        size_t count = 0;
        for (uint32_t i = head; i != NIL; i = pool[i].next) { sum += pool[i].value; count++; }
        printf("sizeof(IdxNode) = %zu, %zu per 64-byte line; %zu nodes, sum %ld, one free() for all\n",
               sizeof(IdxNode), 64 / sizeof(IdxNode), count, sum);
        CHECK(sizeof(IdxNode) == 8 && count == P && sum == 499500, "8-byte nodes, sum 499500");
        free(pool);
    }
}

/* ===========================================================================
 * 8.4 Trees and hash tables
 * ========================================================================= */

static long g_calls = 0;
static int height_macro(const TreeNode *t)      /* the original bug */
{
    g_calls++;
    if (t == NULL) return 0;
    return 1 + MAX(height_macro(t->left), height_macro(t->right));
}
static int height_fixed(const TreeNode *t)
{
    g_calls++;
    if (t == NULL) return 0;
    int l = height_fixed(t->left);
    int r = height_fixed(t->right);
    return 1 + MAX(l, r);
}
static inline int imax(int a, int b) { return a > b ? a : b; }

static void depth_sum(const TreeNode *t, int depth, long *sum, long *count)
{
    if (t == NULL) return;
    *sum += depth;
    (*count)++;
    depth_sum(t->left, depth + 1, sum, count);
    depth_sum(t->right, depth + 1, sum, count);
}

/* Build a perfect BST of keys lo..hi by inserting midpoints first. */
static TreeNode *insert_balanced(TreeNode *root, int lo, int hi)
{
    if (lo > hi) return root;
    int mid = lo + (hi - lo) / 2;
    root = bst_insert(root, mid);
    root = insert_balanced(root, lo, mid - 1);
    return insert_balanced(root, mid + 1, hi);
}

/* FNV-1a with the 64-bit MurmurHash3 finalizer. */
static uint64_t fnv1a_mix(const char *key)
{
    uint64_t h = 14695981039346656037ull;
    for (const unsigned char *p = (const unsigned char *)key; *p; p++) {
        h ^= *p;
        h *= 1099511628211ull;
    }
    h ^= h >> 33; h *= 0xff51afd7ed558ccdull;
    h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53ull;
    h ^= h >> 33;
    return h;
}

static unsigned byte_sum(const char *s)
{
    unsigned sum = 0;
    for (const unsigned char *p = (const unsigned char *)s; *p; p++) sum += *p;
    return sum;
}

static void sub_8_4(void)
{
    example("8.27", "The course BST");
    demo_bst();
    TreeNode *root = NULL;
    int vals[] = { 50, 30, 70, 20, 40, 60, 80 };
    for (size_t i = 0; i < ARRAY_LEN(vals); i++) root = bst_insert(root, vals[i]);
    root = bst_insert(root, 40);   /* duplicate: ignored */
    long dsum = 0, dcount = 0;
    depth_sum(root, 0, &dsum, &dcount);
    CHECK(bst_height(root) == 3 && dcount == 7, "height 3, 7 nodes (duplicate ignored)");
    CHECK(bst_contains(root, 40) && !bst_contains(root, 55), "contains 40, not 55");
    bst_free(root);

    example("8.28", "Insertion order decides the shape");
    {
        TreeNode *sorted = NULL, *shuffled = NULL, *perfect = NULL;
        int keys[1023];
        for (int i = 0; i < 1023; i++) keys[i] = i;
        for (int i = 0; i < 1023; i++) sorted = bst_insert(sorted, keys[i]);
        for (int i = 1022; i > 0; i--) { int j = (int)(rng_next() % (unsigned)(i + 1)); int t = keys[i]; keys[i] = keys[j]; keys[j] = t; }
        for (int i = 0; i < 1023; i++) shuffled = bst_insert(shuffled, keys[i]);
        perfect = insert_balanced(perfect, 0, 1022);
        int hs = bst_height(sorted), hr = bst_height(shuffled), hp = bst_height(perfect);
        long s1 = 0, c1 = 0, s2 = 0, c2 = 0, s3 = 0, c3 = 0;
        depth_sum(sorted, 0, &s1, &c1);
        depth_sum(shuffled, 0, &s2, &c2);
        depth_sum(perfect, 0, &s3, &c3);
        double n = 1023, H = 0;
        for (int k = 1; k <= 1023; k++) H += 1.0 / k;
        double avg_rand = 2 * (1 + 1 / n) * H - 4;
        double h_asym = 4.311 * log(n) - 1.953 * log(log(n));
        printf("BST of 1023 keys: height %d sorted, %d shuffled, %d perfect\n", hs, hr, hp);
        printf("mean depth      : %.2f sorted, %.2f shuffled, %.2f perfect\n",
               (double)s1 / c1, (double)s2 / c2, (double)s3 / c3);
        printf("random-BST theory: mean depth 2(1+1/n)H_n - 4 = %.2f; height ~ 4.311 ln n - 1.953 ln ln n = %.1f\n",
               avg_rand, h_asym);
        CHECK(hs == 1023 && hr == 24 && hp == 10, "heights 1023, 24, 10");
        CHECK_CLOSE((double)s1 / c1, 511.0, 1e-12, "sorted mean depth (n-1)/2");
        CHECK_CLOSE((double)s3 / c3, 8194.0 / 1023.0, 1e-12, "perfect mean depth 8194/1023");
        CHECK(fabs((double)s2 / c2 - avg_rand) < 0.25 * avg_rand, "shuffled mean depth near theory");
        CHECK_CLOSE(avg_rand, 11.03, 0.01, "theory 11.03");
        CHECK_CLOSE(h_asym, 26.1, 0.01, "asymptotic height 26.1");
        CHECK_CLOSE(4.311 * log(n), 29.9, 0.01, "leading term 29.9");
        bst_free(sorted);
        bst_free(shuffled);
        bst_free(perfect);
    }

    example("8.29", "Counting the calls of a macro-based height");
    {
        printf("tree              nodes  height  calls with MAX(f(l), f(r))  calls fixed\n");
        for (int n = 10; n <= 20; n += 10) {
            TreeNode *chain = NULL;
            for (int i = 0; i < n; i++) chain = bst_insert(chain, i);
            g_calls = 0;
            int h1 = height_macro(chain);
            long buggy = g_calls;
            g_calls = 0;
            int h2 = height_fixed(chain);
            long fixed = g_calls;
            printf("chain (sorted)    %5d  %6d  %26ld  %11ld\n", n, h1, buggy, fixed);
            CHECK(h1 == n && h2 == n, "same height");
            CHECK(buggy == 3L * (1L << n) - 2 && fixed == 2L * n + 1, "3*2^n - 2 against 2n + 1");
            bst_free(chain);
        }
        for (int h = 3; h <= 10; h += 7) {
            TreeNode *perfect = insert_balanced(NULL, 1, (1 << h) - 1);
            g_calls = 0;
            int h1 = height_macro(perfect);
            long buggy = g_calls;
            g_calls = 0;
            int h2 = height_fixed(perfect);
            long fixed = g_calls;
            long pow3 = 1;
            for (int k = 0; k <= h; k++) pow3 *= 3;
            printf("perfect           %5d  %6d  %26ld  %11ld\n", (1 << h) - 1, h1, buggy, fixed);
            CHECK(h1 == h && h2 == h, "same height");
            CHECK(buggy == (pow3 - 1) / 2 && fixed == 2L * ((1L << h) - 1) + 1, "(3^(h+1)-1)/2 against 2n+1");
            bst_free(perfect);
        }
    }

    example("8.30", "Arguments with side effects");
    {
        int i = 5, j = 3;
        int m = MAX(i++, j);
        printf("MAX(i++, j)  with i = 5, j = 3: result %d, i is now %d\n", m, i);
        CHECK(m == 6 && i == 7, "macro increments twice");
        i = 5;
        m = imax(i++, j);
        printf("imax(i++, j) with i = 5, j = 3: result %d, i is now %d\n", m, i);
        CHECK(m == 5 && i == 6, "function increments once");
    }

    example("8.31", "The course hash table");
    demo_hash_table();
    {
        HashTable t;
        hash_init(&t);
        hash_put(&t, "bob", 25);
        hash_put(&t, "bob", 26);
        int out = 0;
        size_t b = hash_string("bob") % HASH_BUCKETS;
        size_t chain = 0;
        for (HashEntry *e = t.buckets[b]; e; e = e->next) chain++;
        CHECK(hash_get(&t, "bob", &out) && out == 26 && chain == 1, "update in place, no duplicate");
        hash_free(&t);
    }

    example("8.32", "Why every anagram collides");
    {
        const char *words[] = { "listen", "silent", "enlist", "tinsel", "inlets" };
        printf("key     byte sum  (5381+sum)%%16  djb2%%16  djb2%%32  djb2%%17  mixed%%16\n");
        bool all16 = true, all32 = true, formula = true;
        unsigned b17[5], m16[5];
        for (int i = 0; i < 5; i++) {
            unsigned long h = hash_string(words[i]);
            unsigned sum = byte_sum(words[i]);
            b17[i] = (unsigned)(h % 17);
            m16[i] = (unsigned)(fnv1a_mix(words[i]) % 16);
            printf("%-7s %8u  %13u  %7lu  %7lu  %7u  %8u\n", words[i], sum, (5381 + sum) % 16,
                   h % 16, h % 32, b17[i], m16[i]);
            all16 &= (h % 16 == 4);
            all32 &= (h % 32 == 20);
            formula &= (h % 16 == (5381 + sum) % 16) && (h % 32 == (5381 + sum) % 32);
        }
        int distinct17 = 0, distinct_mix = 0;
        for (int i = 0; i < 5; i++) {
            bool new17 = true, newm = true;
            for (int k = 0; k < i; k++) { new17 &= (b17[k] != b17[i]); newm &= (m16[k] != m16[i]); }
            distinct17 += new17;
            distinct_mix += newm;
        }
        printf("distinct buckets: djb2%%16 1, djb2%%17 %d, mixed%%16 %d\n", distinct17, distinct_mix);
        CHECK(all16 && all32 && formula, "bucket 4 of 16, 20 of 32, from the byte sum");
        CHECK(byte_sum("listen") == 655 && 5381 % 16 == 5 && (5381 + 655) % 16 == 4, "5 + 655 = 660 = 4 mod 16");
        CHECK(distinct17 >= 4 && distinct_mix >= 3, "prime modulus and mixing separate them");
    }

    example("8.33", "Load factor and probe counts");
    {
        enum { NK = 4096, MB = 1024 };
        size_t *len = calloc(MB, sizeof *len);
        if (len == NULL) { CHECK(false, "calloc"); return; }
        char key[32];
        for (int i = 0; i < NK; i++) {
            snprintf(key, sizeof key, "w%d", i);
            len[fnv1a_mix(key) % MB]++;
        }
        /* A successful search for the k-th key of a chain costs k probes
         * (keys are prepended; position within a chain is what matters),
         * so a chain of length L contributes 1 + 2 + ... + L. */
        double hit = 0, miss = 0;
        size_t longest = 0, emptyb = 0;
        for (int b = 0; b < MB; b++) {
            hit += (double)len[b] * (double)(len[b] + 1) / 2;
            if (len[b] > longest) longest = len[b];
            if (len[b] == 0) emptyb++;
        }
        hit /= NK;
        for (int i = 0; i < NK; i++) {          /* absent keys probe a whole chain */
            snprintf(key, sizeof key, "absent%d", i);
            miss += (double)len[fnv1a_mix(key) % MB];
        }
        miss /= NK;
        double alpha = (double)NK / MB;
        printf("n = %d keys, m = %d buckets: load factor %.2f, longest chain %zu, empty buckets %zu\n",
               NK, MB, alpha, longest, emptyb);
        printf("probes per hit : %.3f  (theory 1 + (n-1)/(2m) = %.4f)\n", hit, 1 + (NK - 1) / (2.0 * MB));
        printf("probes per miss: %.3f  (theory alpha = %.2f)\n", miss, alpha);
        printf("empty buckets expected m e^-alpha = %.1f\n", MB * exp(-alpha));
        CHECK(fabs(hit - 3.0) < 0.15 && fabs(miss - 4.0) < 0.2, "probes near 1 + a/2 and a");
        CHECK_CLOSE(1 + (NK - 1) / (2.0 * MB), 2.99951171875, 1e-12, "1 + 4095/2048");
        CHECK(fabs((double)emptyb - MB * exp(-alpha)) < 8, "empty buckets near m e^-alpha");
        free(len);
    }
}

/* ===========================================================================
 * Exercise answers (not quoted in the chapter)
 * ========================================================================= */

static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 8.1: node sizes with a double and with a char. */
    struct DNode { double v; struct DNode *next; };
    struct CNode { char c; struct CNode *next; };
    printf("8.1: sizeof DNode %zu, CNode %zu\n", sizeof(struct DNode), sizeof(struct CNode));
    CHECK(sizeof(struct DNode) == 16 && sizeof(struct CNode) == 16, "ex 8.1");

    /* 8.3: push_front 1,2,3 gives 3 2 1; push_back gives 1 2 3. */
    {
        ListNode *f = NULL, *b = NULL;
        for (int i = 1; i <= 3; i++) { list_push_front(&f, i); list_push_back(&b, i); }
        const int wf[] = { 3, 2, 1 }, wb[] = { 1, 2, 3 };
        CHECK(list_equals(f, wf, 3) && list_equals(b, wb, 3), "ex 8.3");
        list_free(&f);
        list_free(&b);
    }

    /* 8.7: steps to build 10^5 nodes with push_back. */
    long n5 = 100000;
    printf("8.7: (n-1)(n-2)/2 for n = 1e5: %ld\n", (n5 - 1) * (n5 - 2) / 2);
    CHECK((n5 - 1) * (n5 - 2) / 2 == 4999850001L, "ex 8.7");

    /* 8.8: doubly linked node: 24 bytes, chunk 32. */
    struct DLNode { int v; struct DLNode *prev, *next; };
    printf("8.8: sizeof DLNode %zu, chunk %zu\n", sizeof(struct DLNode), glibc_chunk(sizeof(struct DLNode)));
    CHECK(sizeof(struct DLNode) == 24 && glibc_chunk(24) == 32, "ex 8.8");

    /* 8.11: push 1 2 3, pop, push 4 5, pop all: 5 4 2 1. */
    {
        Stack st;
        int v, got[4], k = 0;
        stack_init(&st);
        for (int i = 1; i <= 3; i++) stack_push(&st, i);
        stack_pop(&st, &v);
        stack_push(&st, 4);
        stack_push(&st, 5);
        while (stack_pop(&st, &v) && k < 4) got[k++] = v;
        CHECK(v == 1 && k == 4 && got[0] == 5 && got[1] == 4 && got[2] == 2 && got[3] == 1, "ex 8.11");
    }

    /* 8.12: queue trace. */
    {
        Queue q;
        int v;
        queue_init(&q);
        for (int i = 0; i < 8; i++) queue_enqueue(&q, i);
        for (int i = 0; i < 5; i++) queue_dequeue(&q, &v);
        CHECK(q.head == 5 && q.size == 3, "ex 8.12 midway");
        for (int i = 8; i < 12; i++) queue_enqueue(&q, i);
        printf("8.12: head %zu size %zu next slot %zu\n", q.head, q.size, (q.head + q.size) % QUEUE_CAPACITY);
        CHECK(q.head == 5 && q.size == 7 && (q.head + q.size) % QUEUE_CAPACITY == 4, "ex 8.12");
    }

    /* 8.15: free-running counters. */
    uint32_t h = 4294967290u, t = 5;
    printf("8.15: size %u\n", t - h);
    CHECK(t - h == 11, "ex 8.15");

    /* 8.18: 5-tap average at 1000 Hz: zeros and gain at 100 Hz. */
    for (int k = 1; k <= 4; k++) {
        double f = k * 1000.0 / 5;
        double hz = sin(PI * f * 5 / 1000) / (5 * sin(PI * f / 1000));
        CHECK(fabs(hz) < 1e-15, "ex 8.18 zero at %g Hz", f);
    }
    double g = sin(PI / 2) / (5 * sin(PI / 10));
    printf("8.18: |H(fs/10)| for N = 5: %.4f\n", g);
    CHECK_CLOSE(g, 0.6472, 1e-4, "ex 8.18 gain");
    CHECK_CLOSE(sin(PI / 10), 0.3090, 1e-4, "ex 8.18 sin(pi/10)");

    /* 8.19: 1024 * 2^16 = 2^26. */
    CHECK(1024ull * 65536ull == (1ull << 26), "ex 8.19");

    /* 8.21: lines touched. */
    CHECK(1000000 * 8 / 64 == 125000 && 1000000 / 2 == 500000, "ex 8.21");

    /* 8.22: 120 ns per node, 2^22 nodes. */
    double secs = 120e-9 * (1 << 22);
    printf("8.22: chase of 2^22 nodes at 120 ns: %.3f s\n", secs);
    CHECK_CLOSE(secs, 0.503, 1e-3, "ex 8.22");

    /* 8.24: n^n is not divisible by n! for n = 3..10. */
    {
        bool never = true;
        for (unsigned long long n = 3; n <= 10; n++) {
            unsigned long long pw = 1, fact = 1;
            for (unsigned long long k = 1; k <= n; k++) { pw *= n; fact *= k; }
            never &= (pw % fact != 0);
        }
        CHECK(never && 256 % 24 != 0, "ex 8.24");
    }

    /* 8.27: struct reorder. */
    struct Bad { bool alive; double x; int id; double y; };
    struct Good { double x, y; int id; bool alive; };
    printf("8.27: sizeof Bad %zu, Good %zu\n", sizeof(struct Bad), sizeof(struct Good));
    CHECK(sizeof(struct Bad) == 32 && sizeof(struct Good) == 24, "ex 8.27");
    CHECK(offsetof(struct Bad, x) == 8 && offsetof(struct Bad, id) == 16 && offsetof(struct Bad, y) == 24,
          "ex 8.27 offsets");

    /* 8.30: BST of 8 3 10 1 6 14 4 7 13: height 4, in-order sorted. */
    {
        TreeNode *r = NULL;
        int ks[] = { 8, 3, 10, 1, 6, 14, 4, 7, 13 };
        for (size_t i = 0; i < ARRAY_LEN(ks); i++) r = bst_insert(r, ks[i]);
        printf("8.30: height %d\n", bst_height(r));
        CHECK(bst_height(r) == 4, "ex 8.30");
        CHECK(r->left->value == 3 && r->left->right->value == 6 && r->left->right->left->value == 4 &&
              r->right->right->value == 14 && r->right->right->left->value == 13, "ex 8.30 shape");
        bst_free(r);
    }

    /* 8.31: insertion orders of 1..3 giving height 3. */
    {
        int perms[6][3] = { {1,2,3}, {1,3,2}, {2,1,3}, {2,3,1}, {3,1,2}, {3,2,1} };
        int paths = 0;
        for (int p = 0; p < 6; p++) {
            TreeNode *tr = NULL;
            for (int k = 0; k < 3; k++) tr = bst_insert(tr, perms[p][k]);
            paths += (bst_height(tr) == 3);
            bst_free(tr);
        }
        printf("8.31: orders giving height 3: %d of 6\n", paths);
        CHECK(paths == 4, "ex 8.31");
    }

    /* 8.33: macro-height calls on a chain of 30, and the fixed count. */
    {
        long calls = 3L * (1L << 30) - 2;
        printf("8.33: 3*2^30 - 2 = %ld, %.1f s at 2 ns\n", calls, calls * 2e-9);
        CHECK(calls == 3221225470L, "ex 8.33");
        CHECK_CLOSE(calls * 2e-9, 6.44, 1e-3, "ex 8.33 time");
        TreeNode *chain = NULL;
        for (int i = 0; i < 30; i++) chain = bst_insert(chain, i);
        g_calls = 0;
        height_fixed(chain);
        CHECK(g_calls == 61, "ex 8.33 fixed calls");
        bst_free(chain);
    }

    /* 8.34: MIN(i++, j) with i = 2, j = 5. */
    {
        int i = 2, j = 5;
        int m = MIN(i++, j);
        printf("8.34: MIN(i++, j) = %d, i = %d\n", m, i);
        CHECK(m == 3 && i == 4, "ex 8.34");
    }

    /* 8.35: left-leaning chain also costs 3*2^n - 2. */
    {
        TreeNode *chain = NULL;
        for (int i = 10; i > 0; i--) chain = bst_insert(chain, i);
        g_calls = 0;
        height_macro(chain);
        CHECK(g_calls == 3070, "ex 8.35");
        bst_free(chain);
    }

    /* 8.36: djb2 of "ab" and "ba". */
    {
        unsigned long a = hash_string("ab"), b = hash_string("ba");
        printf("8.36: djb2(ab) %lu, djb2(ba) %lu, both %%16 = %lu\n", a, b, a % 16);
        CHECK(a == 5863208UL && b == 5863240UL && b - a == 32, "ex 8.36 values");
        CHECK(a % 16 == b % 16 && a % 16 == (5381 + 97 + 98) % 16 && a % 16 == 8 && a % 64 != b % 64,
              "ex 8.36 buckets");
    }

    /* 8.37: probes at alpha = 0.75 and 3. */
    CHECK_CLOSE(1 + 0.75 / 2, 1.375, 1e-12, "ex 8.37 hit");
    CHECK_CLOSE(1 + 3.0 / 2, 2.5, 1e-12, "ex 8.37 hit at 3");
}

int main(void)
{
    sub_8_1();
    sub_8_2();
    sub_8_3();
    sub_8_4();
    exercise_answers();
    return book_finish(8);
}
