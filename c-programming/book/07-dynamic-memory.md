# Chapter 7 — Dynamic Memory

Almost every variable in the first six chapters had a size the compiler
knew and a lifetime the compiler managed; the few heap blocks of
[Chapter 4](04-matrices.md) and [Chapter 6](06-structs-enums-unions.md) were borrowed ahead of time. A local array is created when its
function is entered and destroyed when the function returns; a global
lives as long as the program. Real programs rarely fit that mould. A text
editor does not know how long the file will be; a simulation reads its
grid size from a configuration file; a hash table grows as words arrive.
They need memory whose size is chosen at run time and whose lifetime is
chosen by the programmer. C provides it through four library functions,
`malloc`, `calloc`, `realloc` and `free`, and through one rule that the
language does not enforce: every block you allocate, you must free
exactly once, and never touch again afterwards.

That rule is where C differs most from Python. In Python every object
lives on a heap managed by the interpreter, and a reference count plus a
cycle collector decide when it dies. In C nobody decides for you. The
reward is control: you choose when memory is obtained, how it is laid out
and when it is returned, with no collector pausing the program. The cost
is a family of bugs that do not exist in Python (leaks, use after free,
double free, heap overflows), and most of them are undefined behaviour
that a test run will not reliably reveal. This chapter teaches both
halves: how to write allocation code that is correct by construction, and
how the allocator and the tools underneath really work, so that a crash
in `free` or a report from AddressSanitizer makes sense when it arrives.

[§7.1](07-dynamic-memory.md#71-storage-duration-and-the-heap) places allocated storage among C's four storage
durations and gives the four functions' exact guarantees. [§7.2](07-dynamic-memory.md#72-ownership-and-memory-errors)
is about *ownership*, the discipline that keeps every block freed exactly
once, with the classic bugs and the sanitizers that find them. Sub chapter
7.3 opens up glibc's allocator and builds a small allocator of our own.
[§7.4](07-dynamic-memory.md#74-growable-arrays) proves why the course's growable array, `IntVector`, makes
appends cost O(1) on average. The running examples are the course's own
functions (`make_range`, `my_strdup`, the `vec_*` family), and the program
`examples/ch07.c` prints and checks every number quoted here.

The chapter builds on pointers and pointer arithmetic
([Chapter 5](05-pointers.md)) and on structs, padding and the
strict-aliasing rule ([Chapter 6](06-structs-enums-unions.md)).
[Chapter 8](08-data-structures.md) uses everything here to build linked
lists, stacks and hash tables.

## 7.1 Storage Duration and the Heap

This sub chapter compares the lifetimes C offers, shows where
each kind of object lives in a running process, and then introduces
`malloc`, `calloc`, `realloc` and `free` together with the guarantees the
standard gives about alignment, zero-size requests and failure.

### 7.1.1 Where Objects Live

An *object* in C is a region of storage whose contents represent values
(C11 §3.15). Every object has a *lifetime*, the part of the run during
which storage is guaranteed to be reserved for it, and the standard
classifies lifetimes into four *storage durations*.

#### Four Storage Durations

C11 §6.2.4 names four storage durations:

| Duration | How you get it | Lifetime | Typical home |
|---|---|---|---|
| static | file-scope variables, `static` locals | the whole run | data and bss segments |
| thread | `_Thread_local` variables | one thread's run | per-thread block |
| automatic | ordinary local variables | until the enclosing block exits | the stack |
| allocated | `malloc`, `calloc`, `realloc`, `aligned_alloc` | until `free` | the heap |

*Static* objects are initialized once, before `main` starts, to zero if
you give no initializer (C11 §6.7.9p10), and keep their values between calls.
*Automatic* objects are created afresh every time execution enters their
block and are destroyed when it leaves; their initial value, without an
initializer, is indeterminate. *Allocated* objects are the subject of
this chapter: their lifetime begins when an allocation function returns
and ends when `free` is called on them (§7.22.3p1), regardless of which
function is running.

An analogy helps. Static storage is a house you own: it is there for the
whole of your life. Automatic storage is a café table: yours while you sit
there, for the duration of one function call, and cleared the moment you
leave. Allocated storage is a storage unit you rent by
the month: it stays yours, wherever you go, until you hand back the key,
and if you lose the key without handing it back you keep paying rent.

The most common lifetime bug of beginners is to return the address of an
automatic object. The function's frame is gone when the caller receives
the pointer, and C11 §6.2.4p2 says that "the value of a pointer becomes
indeterminate when the object it points to (or just past) reaches the end
of its lifetime". Using such a pointer is undefined behaviour:

```c
int *broken_range(size_t n)          /* WRONG: never run */
{
    int arr[16];                     /* automatic: dies at return */
    for (size_t i = 0; i < n && i < 16; i++) arr[i] = (int)i;
    return arr;                      /* dangling pointer; GCC warns */
}
```

GCC warns "function returns address of local variable" and, at `-O2`,
actually returns a null pointer in its place, so the bug turns into a
crash. The course's `make_range` does it correctly by asking the heap for
storage whose lifetime the caller controls:

```c
static int *make_range(size_t n)
{
    int *arr = malloc(n * sizeof *arr);
    if (arr == NULL) {
        return NULL;
    }
    for (size_t i = 0; i < n; i++) {
        arr[i] = (int)i;
    }
    return arr;
}
```

**Example 7.1** (Three lifetimes). Two counters differ only in their
storage duration, and `make_range` adds the third lifetime:

```c
static int next_ticket(void) { static int counter = 0; return ++counter; }
static int next_local(void)  { int counter = 0;        return ++counter; }
```

Calling each three times and then calling `make_range(5)` prints:

```text
--- Example 7.1: Three lifetimes
static counter across three calls:    1 2 3
automatic counter across three calls: 1 1 1
make_range(5) on the heap: 0 1 2 3 4 (the caller frees it)
```

The static counter is one object for the whole run, so each call sees the
previous call's increment. The automatic counter is a new object on every
call, initialized to 0 each time. The range array outlives `make_range`
itself, which is exactly why the caller, not `make_range`, must eventually
call `free`.

#### The Process Memory Map

On x86-64 Linux, the book's platform, a running process sees one large
virtual address space divided into regions. From low addresses to high:

| Region | Contents | Grows |
|---|---|---|
| text | machine code, read-only | fixed |
| rodata | string literals, `const` globals | fixed |
| data | initialized static objects | fixed |
| bss | zero-initialized static objects | fixed |
| heap | small `malloc` blocks, extended with `brk` | upwards |
| mappings | shared libraries, large `malloc` blocks (`mmap`) | downwards |
| stack | automatic objects, return addresses | downwards |

The *stack* is the pile of plates of [Chapter 2](02-functions.md): each function call puts a
new plate (its *frame*) on top, and the return takes it off. That
discipline is what makes automatic storage free to allocate (moving one
register) and impossible to keep past the return. The *heap* is a large
warehouse instead: you can take a shelf at any moment and give it back at
any moment, in any order, but somebody has to keep records of which
shelves are taken. That somebody is `malloc`, and the records are the
subject of [§7.3](07-dynamic-memory.md#73-inside-malloc).

The standard speaks only of storage durations; "stack" and "heap" are
the implementation's words, and every debugger and sanitizer uses them.

**Example 7.2** (A heap string outlives the function that made it). The
function below builds a string in an automatic buffer, which dies at
`return`, and hands back a heap copy made by the course's `my_strdup`:

```c
static char *make_greeting(const char *name)
{
    char buf[64];               /* automatic: dies when the function returns */
    snprintf(buf, sizeof buf, "hello, %s", name);
    return my_strdup(buf);      /* allocated: lives until free */
}
```

```text
--- Example 7.2: A heap string outlives the function that made it
make_greeting("world") -> "hello, world" (12 chars, 13 bytes on the heap)
```

The string has 12 characters and needs 13 bytes, one for the terminating
`'\0'` of [§3.3.1](03-arrays-strings.md#331-the-null-terminated-convention). The caller prints it and calls `free(g)`. Copying out
of a local buffer into the heap is the standard way to return text of a
length that is known only at run time.

#### The Stack Is Small, the Heap Is Large

The stack is not only short-lived; it is also small. Linux gives the main
thread a stack of 8 MiB by default (`ulimit -s` prints 8192, in KiB), and
threads created with `pthread_create` typically get the same. Exceeding it
does not produce an error code: the program touches an unmapped guard
page and dies with a segmentation fault. The heap, by contrast, is limited
only by the address space and the machine's memory.

**Example 7.3** (A matrix too big for the stack). A 1000 × 1000 matrix of
`double`, the kind of object
[Chapter 4](04-matrices.md) declared as a local two-dimensional array,
needs

    1000 · 1000 · 8 = 8,000,000 bytes ≈ 7.63 MiB,

which leaves less than 0.4 MiB of the 8 MiB stack for everything else. One
more such matrix, or a slightly bigger one, crashes the program. The heap
version keeps the convenient `m[i][j]` syntax by using a pointer to rows:

```c
enum { BIG_N = 1000 };
double (*m)[BIG_N] = malloc(BIG_N * sizeof *m);   /* 1000 rows of 1000 doubles */
```

Here `m` points to an array of 1000 `double`, so `sizeof *m` is 8000 and
`m[i][j]` scales exactly as in
[§4.3.2](04-matrices.md#432-matrices-on-the-heap).

```text
--- Example 7.3: A matrix too big for the stack
default stack limit (ulimit -s 8192): 8388608 bytes
double m[1000][1000] needs 8000000 bytes = 7.63 MiB
heap matrix filled with i + j: sum = 999000000
```

The sum checks the indexing: `Σᵢ Σⱼ (i + j) = 2 · 1000 · (0 + 1 + … + 999)
= 2 · 1000 · 499500 = 999,000,000`. The stack limit is a property of the
platform, not of C; on Windows the default is 1 MiB. Variable-length
arrays (C11 §6.7.6.2, optional since C11, see `__STDC_NO_VLA__`) make the
problem worse, because their size is chosen at run time and nothing checks
it against the space left.

#### Exercises

**Exercise 7.1.** The function `broken_range` above returns the address of
an automatic array. Give two different correct versions, and say what the
caller must do with the result of each.

<details><summary>Answer</summary>

(a) Allocate with `malloc`, exactly as `make_range` does; the caller owns
the result and must `free` it. (b) Let the caller supply the storage:
`void fill_range(int *out, size_t n)`. Then the caller decides the
lifetime (automatic, static or allocated) and frees only if it allocated.
Declaring the array `static` also compiles, but every call then returns
the same buffer, overwritten by the next call: the trap of `asctime`.

</details>

**Exercise 7.2.** After Example 7.1's three calls, the program calls
`next_ticket()` and `next_local()` four more times. What do the last of
those calls return?

<details><summary>Answer</summary>

`next_ticket` returns 4, 5, 6, 7, so the last value is 7: its counter has
static storage and remembers the earlier three calls. `next_local`
returns 1 every time.

</details>

**Exercise 7.3.** What is the largest `N` for which `double m[N][N]` fits
in an 8 MiB stack, ignoring everything else on the stack? Why is that
still a bad idea?

<details><summary>Answer</summary>

`8 MiB = 8,388,608` bytes holds `1,048,576` doubles, so `N = 1024` fills
it exactly and leaves no room for the frame, return addresses or any
callee. `N = 1023` needs 8,372,232 bytes, leaving 16,376 bytes. Either is
fragile: the limit depends on the platform and the thread, the failure is
a crash rather than an error code, and the program has no way to recover.
Allocate on the heap.

</details>

**Exercise 7.4.** In Python, `xs = [0] * 1000` inside a function creates a
list. Where does the list's storage live, and who frees it? Compare with
`make_range(1000)` in C.

<details><summary>Answer</summary>

On the interpreter's heap; Python has no stack-allocated objects. The
local `xs` holds a reference, and when the last reference disappears the
reference count reaches zero and the interpreter frees the list. In C,
`make_range` also uses the heap, but nobody counts references: the
program must call `free` exactly once.

</details>

### 7.1.2 The Allocation Functions

The standard library header `<stdlib.h>` declares the allocation
functions in C11 §7.22.3. They return `void *`, a pointer to raw memory that
converts implicitly to any object pointer type in C (unlike C++, which
needs a cast).

#### malloc and free

`void *malloc(size_t size)` (C11 §7.22.3.4) returns a pointer to a fresh block
of at least `size` bytes whose contents are indeterminate, or a null
pointer if it cannot. `void free(void *ptr)` (§7.22.3.3) ends the block's
lifetime and returns it to the allocator. Passing to `free` anything other
than a pointer previously returned by an allocation function and not yet
freed is undefined behaviour; `free(NULL)` is defined and does nothing.

Think of `malloc` as a hotel front desk. You ask for a room of a given
size; the clerk finds one, writes your name in the ledger and hands you a
key (the pointer). You may use the room as you like. When you leave you
return the key with `free`, and the clerk marks the room vacant in the
ledger. The clerk never checks whether you kept a copy of the key, and if
you use it later you may walk into somebody else's room.

The course writes every allocation in one idiom, which is worth adopting
everywhere:

```c
int *arr = malloc(n * sizeof *arr);
```

The size comes from the pointer being assigned (`sizeof *arr`), not from
a type name. `sizeof` does not evaluate its operand (C11 §6.5.3.4p2), so
`*arr` is safe here even though `arr` is not yet initialized. If the
element type later changes from `int` to `double`, the allocation changes
with it automatically; with `malloc(n * sizeof(int))` it would silently
stay too small.

**Example 7.4** (make_range and the sizeof *p idiom). Calling the course's
`make_range(5)` and printing with its `print_int_array`:

```text
--- Example 7.4: make_range and the sizeof *p idiom
make_range(5): [0, 1, 2, 3, 4]
bytes requested: 5 * sizeof *arr = 20 (int is 4 bytes)
same idiom for double: 5 * sizeof *d = 40
```

The same expression `5 * sizeof *p` requests 20 bytes for `int *` and 40
for `double *`. The caller then frees both blocks; forgetting either would
make LeakSanitizer fail the book's build ([§7.2.3](07-dynamic-memory.md#723-sanitizers-and-valgrind)).

#### calloc and Zeroed Memory

`void *calloc(size_t nmemb, size_t size)` (C11 §7.22.3.2) allocates an array
of `nmemb` objects of `size` bytes each and sets every byte to zero.
`malloc` leaves the contents indeterminate: in practice a recycled block
still holds whatever its previous owner wrote, and a fresh block from the
operating system happens to be zero, which is how uninitialized-memory
bugs hide during testing and appear in production.

`calloc` has two advantages beyond zeroing. It takes the count and the
size separately, so it can detect that their product overflows ([§7.4.2](07-dynamic-memory.md#742-amortized-cost-and-growth-policy)).
And for large blocks it is often free: memory fresh from `mmap` is already
zero, and glibc skips the `memset` in that case.

**Example 7.5** (calloc returns zeroed memory). The course's demo
allocates four zeroed `int`s; the example adds a `double` and a pointer:

```text
--- Example 7.5: calloc returns zeroed memory
calloc'd zeros: [0, 0, 0, 0]
all-bits-zero double == 0.0: yes
all-bits-zero pointer == NULL: yes (true here, not promised by C11)
```

The last two lines deserve care. `calloc` sets *bytes* to zero. For
integer types all-bits-zero is the value 0 (C11 §6.2.6.2). For `double` it is
+0.0 in IEEE 754, which C11 does not require but every current platform
uses. For pointers the standard does not promise that a null pointer is
all-bits-zero (§6.3.2.3 defines null pointers by the constant `0`, not by
their bits). On x86-64 it is, so `calloc` of a struct of pointers yields
null pointers, but portable code assigns `NULL` explicitly.

#### realloc

`void *realloc(void *ptr, size_t size)` (C11 §7.22.3.5) changes the size of
a block. It returns a pointer to a block of the new size whose first
`min(old, new)` bytes equal the old contents. The pointer may be the same
(the block grew or shrank in place) or different (the allocator found new
space, copied the bytes and freed the old block). Three special cases
matter:

- `realloc(NULL, size)` behaves exactly like `malloc(size)`. The course's
  `vec_push` relies on this for the first push, when `data` is `NULL`.
- If `realloc` fails, it returns `NULL` and **the old block is untouched
  and still owned by the caller**. [§7.4.1](07-dynamic-memory.md#741-the-intvector) shows why this forces a
  temporary variable.
- `realloc(ptr, 0)` is implementation-defined in C11 and C17, and C23
  makes it undefined. Never rely on it; call `free` instead.

The moving-house analogy fits: if the next plot is empty, `realloc`
builds an extension; otherwise it buys a bigger house elsewhere, moves the
furniture and sells the old one. Either way, any address you wrote down
for the old house may now be wrong.

**Example 7.6** (realloc keeps the prefix). A buffer of four `int`s grows
to eight and then shrinks to two:

```c
int *grown = realloc(buf, 8 * sizeof *grown);
if (grown != NULL) {
    buf = grown;                   /* only now forget the old pointer */
    for (int i = 4; i < 8; i++) buf[i] = i + 1;
}
```

```text
--- Example 7.6: realloc keeps the prefix
before: 1 2 3 4 (4 ints)
after realloc to 8: 1 2 3 4 5 6 7 8
after shrinking to 2: 1 2
realloc(NULL, 3 * sizeof(int)) acts as malloc: got a block
```

The four old values survive the growth; the new slots 5 to 8 were
indeterminate until the loop stored into them. Shrinking keeps the first
two. Any pointer *into* the old block (say `&buf[2]` saved before the
call) must be considered dangling afterwards, even if the block happened
not to move.

#### Exercises

**Exercise 7.5.** Write `int *copy_ints(const int *src, size_t n)`, which
returns a heap copy of `n` integers, or `NULL` on failure. Use the
`sizeof *p` idiom.

<details><summary>Answer</summary>

```c
int *copy_ints(const int *src, size_t n)
{
    int *dst = malloc(n * sizeof *dst);
    if (dst != NULL && n > 0) {
        memcpy(dst, src, n * sizeof *dst);
    }
    return dst;
}
```

For very large `n` the product can overflow; [§7.4.2](07-dynamic-memory.md#742-amortized-cost-and-growth-policy) adds the guard.

</details>

**Exercise 7.6.** Find the bug in `int *p = malloc(n * sizeof(p));`. How
many bytes does it request for `n = 10` on the book's platform, and how
many are needed? What happens with the same mistake for `char`?

<details><summary>Answer</summary>

`sizeof(p)` is the size of the *pointer* (8 bytes on LP64), not of the
pointee. For `n = 10` it requests 80 bytes where 40 are needed: wasteful
but harmless. For `char *s = malloc(n * sizeof(s))` it requests 8 bytes
per character, again wasteful. The dangerous mirror image is a
too-small type, `double *d = malloc(n * sizeof(float))`, which
under-allocates by half. Writing `sizeof *p` avoids every variant.

</details>

**Exercise 7.7.** `double *a = malloc(3 * sizeof *a);` is followed by
`printf("%f\n", a[0]);`. What does the standard say this prints? What
would `calloc(3, sizeof *a)` print?

<details><summary>Answer</summary>

Nothing definite: the contents are indeterminate (C11 §7.22.3.4), and
reading them is at best an unspecified value and, for types with trap
representations, undefined behaviour. A fresh block may print `0.000000`
and a recycled one garbage; Valgrind and Clang's MemorySanitizer report
the read. With `calloc` it prints `0.000000` on any IEEE 754 platform.

</details>

**Exercise 7.8.** Why can `realloc` not simply always grow a block in
place? Give a scenario using two blocks.

<details><summary>Answer</summary>

The bytes after the block may belong to another live block. If `a =
malloc(100)` and `b = malloc(100)` are adjacent, growing `a` to 300 bytes
in place would overwrite `b`. The allocator must then find 300 free bytes
elsewhere, copy `a`'s 100 bytes there and free the old block. Only when
the following space is free (or is the top of the heap) can it extend in
place.

</details>

### 7.1.3 Guarantees and Edge Cases

The allocation functions make a short list of promises in C11 §7.22.3p1. This
section takes them one at a time: alignment, zero-size requests, and what
happens when memory runs out.

#### Alignment

Every type has an *alignment* requirement: the address of an object must
be a multiple of `_Alignof(T)` (C11 §6.2.8,
[§6.2.1](06-structs-enums-unions.md#621-alignment)). On x86-64, `int` needs 4,
`double` and pointers need 8, and `long double` needs 16. Since `malloc`
does not know what type you will store, §7.22.3p1 requires its result to
be "suitably aligned so that it may be assigned to a pointer to any type
of object with a fundamental alignment requirement". The strictest
fundamental alignment is that of `max_align_t` (§7.19), which is 16 on the
book's platform, so every `malloc` result is a multiple of 16.

For larger alignments, such as a 64-byte cache line or a 32-byte AVX
vector, C11 adds `void *aligned_alloc(size_t alignment, size_t size)`
(C11 §7.22.3.1). C11 requires `size` to be a multiple of `alignment`; C17
relaxed that, but portable code still rounds the size up. The result is
released with plain `free`.

**Example 7.7** (Alignment of malloc and aligned_alloc). The program
checks every request from 1 to 64 bytes and one aligned request; the
address itself is not printed, only its remainder:

```text
--- Example 7.7: Alignment of malloc and aligned_alloc
_Alignof(max_align_t) = 16
malloc(1) .. malloc(64): 0 pointers not a multiple of 16
aligned_alloc(64, 256): address mod 64 = 0
```

Even `malloc(1)` returns a 16-byte-aligned block. That is one reason why
small allocations cost more than they appear to: [§7.3](07-dynamic-memory.md#73-inside-malloc) shows
that the allocator rounds every chunk to a multiple of 16.

#### Zero-Size Requests

What should `malloc(0)` return? The standard leaves the choice to the
implementation (C11 §7.22.3p1): either a null pointer, or a unique non-null
pointer "as if the size were some nonzero value, except that the returned
pointer shall not be used to access an object". glibc chooses the second
and hands out a minimum-sized chunk. Portable code must accept either, and
in particular must not treat `NULL` from `malloc(0)` as an out-of-memory
error.

**Example 7.8** (A zero-byte request).

```text
--- Example 7.8: A zero-byte request
malloc(0) on this platform: a unique non-null pointer
either way it may be passed to free, and never dereferenced
```

Zero-size requests arise naturally, for instance `make_range(0)`. Code
that treats `NULL` as out of memory should therefore test
`p == NULL && n > 0`.

#### Allocation Failure

`malloc` returns `NULL` when it cannot satisfy a request, and the course
checks every result: `make_range` returns `NULL` to its caller,
`my_strdup` copies only when `copy != NULL`, and `vec_push` returns
`false`. Dereferencing an unchecked null pointer is undefined behaviour;
on Linux it usually crashes at once, but a large offset from `NULL` can
reach a mapped page and corrupt memory instead.

On Linux, failure is rarer and stranger than the standard suggests.
Linux *overcommits* by default: `malloc` reserves address space, and
physical pages are assigned only when first touched, so a large `malloc`
can succeed without memory to back it (Exercise 7.12). Checking for
`NULL` is still mandatory: other systems do not overcommit, resource
limits (`ulimit -v`) apply, and a hostile size ([§7.4.2](07-dynamic-memory.md#742-amortized-cost-and-growth-policy)) can make any
request fail.

Because failure is rare, error paths are rarely tested. The cure is to
make allocation *injectable*: pass the allocator as a function pointer, as
[§5.4.1](05-pointers.md#541-functions-as-values)'s
`apply_operation` passes an operation, and substitute one
that fails on demand.

**Example 7.9** (Testing the failure path). A variant of `make_range`
takes the allocator as a parameter of type `void *(*)(size_t)`:

```c
typedef void *(*AllocFn)(size_t);

static void *always_fail(size_t n) { (void)n; return NULL; }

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
```

```text
--- Example 7.9: Testing the failure path
make_range_with(malloc, 3):      0 1 2
make_range_with(always_fail, 3): NULL, caller reports out of memory
```

With `malloc` the function behaves like the course's; with `always_fail`
it returns `NULL` instead of writing through a null pointer. Example 7.12
extends the idea to an allocator that fails on the k-th call, which tests
every error path of a function in turn.

#### Exercises

**Exercise 7.9.** Allocators round sizes up to a multiple of 16 with
`(n + 15) & ~(size_t)15`. Evaluate it for `n = 1, 16, 17, 100` and
explain why it works.

<details><summary>Answer</summary>

16, 16, 32, 112. Adding 15 pushes any `n` that is not already a multiple
of 16 past the next multiple; clearing the low four bits (the mask
`~15` has them zero) then rounds down to that multiple. A multiple of 16
plus 15 rounds back down to itself. The trick needs the alignment to be a
power of two; [§11.2.1](11-bit-manipulation.md#1121-the-four-single-bit-operations)
returns to such masks.

</details>

**Exercise 7.10.** A program calls `aligned_alloc(64, 100)`. What is
wrong under C11, and what size should it request instead?

<details><summary>Answer</summary>

C11 §7.22.3.1 requires the size to be an integral multiple of the
alignment; 100 is not a multiple of 64, so the behaviour is undefined in
C11 (C17 relaxed the rule). Round up: `(100 + 63) & ~(size_t)63 = 128`.

</details>

**Exercise 7.11.** A library function calls `exit(1)` when `malloc`
returns `NULL`. An application function does the same. Which of the two
is defensible, and why?

<details><summary>Answer</summary>

The application may decide that running out of memory is fatal (many
wrap `malloc` in an `xmalloc` that exits). A library must not decide for
its callers: an editor would rather save the user's work, a server would
rather drop one request. Libraries return an error and let the caller
choose.

</details>

**Exercise 7.12.** On a Linux machine with 8 GiB of memory, 4 GiB of
swap and default overcommit settings, `malloc` of 10 GiB may succeed. Explain how, and
what happens when the program then writes to every byte.

<details><summary>Answer</summary>

The request is served by `mmap`, which reserves address space only;
physical pages are assigned on first touch, and the default heuristic
overcommit policy accepts it, because it refuses only a single request
larger than RAM plus swap (12 GiB here). As the program writes, memory runs out
and the kernel's OOM killer terminates a process, quite possibly this
one, with `SIGKILL`. No `NULL` is ever returned.

</details>

## 7.2 Ownership and Memory Errors

The allocation functions are simple; using them correctly in ten
thousand lines is not. For every block, exactly one part of the program
must free it, exactly once, after everyone has stopped using it. This sub
chapter names that responsibility, shows the patterns that manage it,
catalogues what goes wrong, and introduces the tools that catch it.

### 7.2.1 Ownership

The *owner* of a block is the piece of code (a function, a struct, a
module) responsible for freeing it. C has no syntax for ownership, unlike
Rust, where the compiler tracks it, or C++, where `std::unique_ptr` encodes
it in a type. In C it lives in names, comments and conventions, and those
conventions must be followed consistently.

#### Owners and Borrowers

A function that returns a fresh block *transfers ownership* to its
caller. The course documents this for `make_range` ("ownership transfers
to the caller, who must `free` it") and for `my_strdup`:

```c
static char *my_strdup(const char *s)
{
    size_t len = strlen(s);
    char *copy = malloc(len + 1);
    if (copy != NULL) {
        memcpy(copy, s, len + 1);
    }
    return copy;
}
```

The parameter `s`, by contrast, is *borrowed*: `my_strdup` reads it
during the call and keeps nothing. The `const` says it will not be
modified, and the absence of a `free` says it will not be released. A
library card is a good picture: the borrower may read the book, must not
write in it, and must not sell it. The owner may do all three.

Strings are where ownership bugs cluster. `strlen` counts characters but
not the terminating `'\0'`, so the allocation needs `len + 1`
bytes, and `memcpy` copies `len + 1` bytes to bring the terminator along.

**Example 7.10** (my_strdup and the +1). The course's demo string is 11
characters long:

```text
--- Example 7.10: my_strdup and the +1
strlen("heap string") = 11, my_strdup allocates 12 bytes
my_strdup      : "heap string"
after copy[0] = 'H': copy "Heap string", original "heap string"
```

The copy is an independent object: modifying it leaves the original, a
string literal that must never be modified, intact. That is the point of
duplicating: the caller receives text it owns and may change and keep.
POSIX provides the same function as `strdup`, and C23 adds `strdup` and
`strndup` to the standard library.

#### Init and Free Pairs

For structs that own memory, the course pairs a constructor with a
destructor. `vec_init` puts an `IntVector` into a known empty state and
`vec_free` releases its buffer and restores that state:

```c
static void vec_free(IntVector *v)
{
    free(v->data);
    v->data = NULL;
    v->size = 0;
    v->capacity = 0;
}
```

Resetting the fields costs three stores and buys two properties. Calling
`vec_free` twice is harmless, because the second call passes `NULL` to
`free`. And the vector is immediately reusable: since `realloc(NULL, n)`
acts as `malloc`, the next `vec_push` starts from scratch.

**Example 7.11** (vec_free leaves a safe, empty vector).

```text
--- Example 7.11: vec_free leaves a safe, empty vector
after vec_free: data NULL, size 0, capacity 0
second vec_free: harmless, free(NULL) does nothing
reused after free: size 1, capacity 4, element 42
```

The pair is C's constructor and destructor: every `_init` is matched by
one `_free` on every path out of the owner's scope.

#### Cleanup on Every Path

A function that acquires several resources must release the ones already
acquired when a later step fails. Nesting `if`s for three allocations
gets deep quickly, and copying the cleanup code into each failure branch
invites mistakes. The idiom used in the Linux kernel and most large C
code bases is a single cleanup label reached by `goto`:

```c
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
```

Setting all three pointers to `NULL` first is what makes the single label
work: whichever allocation failed, the cleanup frees the ones that
succeeded and passes `NULL` for the rest. Here `t_malloc` and `t_free`
are a *tracking allocator* defined in `ch07.c`: they forward to `malloc`
and `free`, record every live block in a table, and can be told to fail
on the k-th call.

**Example 7.12** (goto cleanup under injected failures). Running
`record_init` with a failure injected at each of the three allocations,
then without failure:

```text
--- Example 7.12: goto cleanup under injected failures
failure at allocation 1: record_init false, live blocks afterwards 0
failure at allocation 2: record_init false, live blocks afterwards 0
failure at allocation 3: record_init false, live blocks afterwards 0
no failure: record_init true, live blocks 3; after record_free 0
```

Every error path leaves nothing behind. Injecting failures one call at a
time is a cheap and thorough test, and it is the "failing allocator hook"
of the course's test sketch.

#### Exercises

**Exercise 7.13.** Write `char *my_strndup(const char *s, size_t n)`,
which copies at most `n` characters of `s` and always terminates the
copy. What do `my_strndup("heap string", 4)` and `my_strndup("ab", 10)`
return?

<details><summary>Answer</summary>

```c
char *my_strndup(const char *s, size_t n)
{
    size_t len = 0;
    while (len < n && s[len] != '\0') len++;   /* never read past n */
    char *copy = malloc(len + 1);
    if (copy != NULL) {
        memcpy(copy, s, len);
        copy[len] = '\0';
    }
    return copy;
}
```

They return `"heap"` and `"ab"`. Calling `strlen(s)` first would be
wrong when `s` is not terminated within `n` bytes.

</details>

**Exercise 7.14.** What goes wrong here?

```c
IntVector v, w;
vec_init(&v);
vec_push(&v, 1);
w = v;              /* struct assignment */
vec_free(&v);
printf("%d\n", vec_get(&w, 0));
```

<details><summary>Answer</summary>

Struct assignment copies the three fields, so `w.data` points at the same
buffer as `v.data` (a *shallow copy*). `vec_free(&v)` frees that buffer
and resets `v`, but `w` still holds the old pointer, size 1 and capacity
4. `vec_get(&w, 0)` passes its bounds check and reads freed memory:
undefined behaviour, reported by ASan as heap-use-after-free. A struct
that owns memory needs an explicit copy function (`vec_copy`) that
allocates a new buffer.

</details>

**Exercise 7.15.** In Example 7.12, which calls to `t_free` actually
release memory when the second allocation fails?

<details><summary>Answer</summary>

Only `t_free(r->name)`. At the label, `r->index` and `r->values` are
still `NULL` (the second allocation returned `NULL`, and the third never
ran), so those calls do nothing. The program checks that no block is
live afterwards.

</details>

**Exercise 7.16.** [Chapter 6](06-structs-enums-unions.md#631-named-integer-constants)'s `color_name(Color c)` returns a
`const char *`. Must the caller free it? How should its comment say so?

<details><summary>Answer</summary>

No. It returns a pointer to a string literal, which has static storage
duration; passing it to `free` is undefined behaviour. A comment such as
"returns a pointer to a static string; do not free" states it, and the
`const` in the return type hints at it. Functions that return owned
memory say "caller must free" instead.

</details>

### 7.2.2 The Classic Bugs

Memory errors fall into a few families. Each is easy to describe and
hard to find by testing, because the program often keeps running after
the mistake, with damage that surfaces far away.

#### Leaks

A *leak* is a block that is no longer reachable but was never freed. A
single leak in a short program is harmless, since the operating system
reclaims everything at exit. A leak in a loop, a server or a library
grows without bound. The typical cause is an early `return` that skips
the `free` at the bottom of a function.

**Example 7.13** (Finding a leak with a tracking allocator). The function
below copies a line into a buffer and parses a number, but returns early
for comment lines:

```c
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
```

The fixed version, `parse_fixed`, computes its result into a variable and
reaches a single `t_free` on every path. The tracking allocator shows the
difference:

```text
--- Example 7.13: Finding a leak with a tracking allocator
parse_leaky("42"):        42, live blocks afterwards 0
parse_leaky("# comment"): -1, live blocks afterwards 1 (64 bytes leaked)
parse_fixed("# comment"): -1, live blocks afterwards 0
```

The test of the normal path passes, and only the comment line exposes
the leak, which is exactly why leaks survive testing. (The program then
frees the leaked block through the tracker's table, so that LeakSanitizer
does not fail the build.)

#### Dangling Pointers, Use After Free and Double Free

After `free(p)`, the value of `p` is indeterminate (C11 §6.2.4p2), and so is
every copy of it. Reading or writing through it is a *use after free*,
and calling `free` on it again is a *double free* (§7.22.3.3p2); both are
undefined behaviour. In practice the freed block goes back on a free list
and the next `malloc` of a similar size hands it to someone else; a write
through the stale pointer corrupts that object, or the allocator's own
list pointers stored inside the free block, a classic exploit target.

```c
int *p = malloc(sizeof *p);
int *q = p;          /* a second key to the same room */
free(p);
*q = 1;              /* WRONG: use after free; never run */
free(q);             /* WRONG: double free */
```

A partial defence is to null a pointer as you free it, so that a later
`free` is harmless and a later dereference crashes deterministically.

**Example 7.14** (FREE_AND_NULL). A macro does both steps; the
`do { … } while (0)` wrapper, explained in
[Chapter 12](12-advanced-topics.md), makes it behave as
one statement:

```c
#define FREE_AND_NULL(p) do { free(p); (p) = NULL; } while (0)
```

```text
--- Example 7.14: FREE_AND_NULL
after FREE_AND_NULL(p): p == NULL
FREE_AND_NULL(p) again: free(NULL) does nothing, p still NULL
```

Notice what the macro cannot do: it nulls `p`, not `q`. Copies of a
pointer are spare keys, and changing the lock on one door does nothing
about keys already handed out. The real defence is ownership: one owner
frees, and borrowers do not keep pointers beyond the owner's lifetime.

#### Heap Overflows and Off-by-One Errors

Writing past the end of a heap block is a *heap buffer overflow*. The
commonest cause is forgetting the terminator's byte, the "+1" of
`my_strdup`. Because a small overflow lands in the allocator's
bookkeeping for the next block ([§7.3.1](07-dynamic-memory.md#731-glibcs-chunks-bins-and-arenas)), the crash, if any, comes later,
typically inside `free` or `malloc`, with glibc's messages such as
"free(): invalid next size".

The safest way to size a formatted string is to let `snprintf` measure
it. Called with a null buffer and size 0, `snprintf` writes nothing and
returns the number of characters it would have written (C11 §7.21.6.5p3):

```c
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
```

**Example 7.15** (Measure, allocate, fill).

```text
--- Example 7.15: Measure, allocate, fill
bytes needed for "", "a", "heap string": 1, 2, 12
join_words("heap", "string"): "heap string" (11 chars, 12 bytes allocated)
```

Even the empty string needs one byte. Unlike `strcpy`/`strcat` into a
buffer sized by hand, measure-allocate-fill computes the size with the
same format string that produces the text, so the two cannot disagree.

#### Exercises

**Exercise 7.17.** Find the bugs:

```c
char *concat(const char *a, const char *b)
{
    char *s = malloc(strlen(a) + strlen(b));
    strcpy(s, a);
    strcat(s, b);
    return s;
}
```

How many bytes does it allocate for `concat("heap", "string")`, and how
many are written?

<details><summary>Answer</summary>

It allocates 10 bytes and writes 11 (ten characters and the terminator):
a one-byte heap overflow. It also never checks `malloc` for `NULL`. Fix:
`size_t la = strlen(a), lb = strlen(b); char *s = malloc(la + lb + 1);
if (!s) return NULL; memcpy(s, a, la); memcpy(s + la, b, lb + 1);`.

</details>

**Exercise 7.18.** After `free(p); p = NULL;`, is `if (q) *q = 1;` safe,
where `q` was copied from `p` before the `free`?

<details><summary>Answer</summary>

No. `q` still holds the old address (it is not null), so the test passes
and the store is a use after free. Strictly, even reading `q`'s value is
problematic, since it became indeterminate when the block was freed.
Nulling one copy protects only that copy.

</details>

**Exercise 7.19.** Write `char *repeat(const char *s, size_t k)`, which
returns `s` repeated `k` times (`repeat("ab", 3)` is `"ababab"`). Guard
the size computation against overflow.

<details><summary>Answer</summary>

```c
char *repeat(const char *s, size_t k)
{
    size_t len = strlen(s);
    if (k != 0 && len > (SIZE_MAX - 1) / k) return NULL;  /* len*k+1 overflows */
    size_t total = len * k;
    char *out = malloc(total + 1);
    if (out == NULL) return NULL;
    for (size_t i = 0; i < k; i++) memcpy(out + i * len, s, len);
    out[total] = '\0';
    return out;
}
```

The program checks `"ababab"` and that a count of `SIZE_MAX/2 + 1` is
refused.

</details>

**Exercise 7.20.** A program overflows a 24-byte heap block by two bytes
and keeps running. Several calls later it aborts inside `free` with
"free(): invalid next size (fast)". Explain the delay.

<details><summary>Answer</summary>

The overflow overwrote the next chunk's size field, which glibc stores
directly after the 24 usable bytes ([§7.3.1](07-dynamic-memory.md#731-glibcs-chunks-bins-and-arenas)). Nothing checks it at the
write; only when `free` later inspects the neighbour does glibc notice an
impossible size and abort, far from the bug.

</details>

### 7.2.3 Sanitizers and Valgrind

Since memory errors are undefined behaviour, the compiler is not obliged
to diagnose them, and the hardware usually does not notice them. Dynamic
tools fill the gap. The book builds every example program with
`-fsanitize=address,undefined -fno-sanitize-recover`, so any detected
error aborts the run.

#### AddressSanitizer's Shadow Memory

AddressSanitizer (ASan; Serebryany et al., 2012) has two parts. The
compiler inserts a check before every load and store, and a run-time
library replaces `malloc` and `free`. The check consults *shadow memory*:
one shadow byte describes eight bytes of application memory (a
*granule*). On x86-64 the shadow byte of address `a` lives at

    shadow(a) = (a >> 3) + 0x7fff8000.

A shadow value of 0 means all eight bytes are addressable; a value k from
1 to 7 means only the first k are; negative values mark poisoned regions
such as heap redzones (`fa`) and freed memory (`fd`). Each `malloc` is
surrounded by *redzones*, poisoned bytes that make overflows land in
memory the check rejects, and each `free`d block is poisoned and held in
a *quarantine* for a while instead of being reused at once, so that a use
after free hits poisoned memory rather than someone else's object.

**Example 7.16** (Shadow bytes). The program evaluates the address
formula for one heap address and encodes the shadow of three block sizes:

```text
--- Example 7.16: Shadow bytes
shadow of 0x602000000010 is 0x0c047fff8002
malloc(13): shadow 00 05 then redzone
malloc(16): shadow 00 00 then redzone
malloc( 1): shadow 01    then redzone
```

A 13-byte block is one full granule (`00`) and a partial granule of 5
bytes (`05`); an access to byte 13 reads the second shadow byte, sees that
only 5 bytes of that granule are valid, and reports a heap-buffer-overflow
naming the block, its size and the stack where it was allocated. The
shift by 3 is division by 8, and the constant offset places the shadow
region where the application never maps memory.

#### What the Tools Catch and Miss

ASan catches an access only if it lands in poisoned memory. An overflow
just past the end hits the redzone; a large stride can leap over it into
another live block, where the check sees valid memory. Redzones are at
least 16 bytes by default and larger for larger blocks.

**Example 7.17** (Overflows near and far). For a heap array `int a[100]`
(400 bytes), the program computes how far past the end each index lies:

```text
--- Example 7.17: Overflows near and far
a[ 100]:    0 bytes past the end -> inside the minimum 16-byte redzone
a[ 103]:   12 bytes past the end -> inside the minimum 16-byte redzone
a[ 104]:   16 bytes past the end -> beyond the minimum redzone
a[1000]: 3600 bytes past the end -> beyond the minimum redzone
```

Off-by-one errors, the common case, are always caught. `a[1000]` is
caught only if those bytes happen to be poisoned. The main tools compare
as follows:

| Tool | How | Slowdown | Finds |
|---|---|---|---|
| ASan | compile-time checks, shadow memory | about 2× | overflows (heap, stack, global), use after free, double free |
| LeakSanitizer | scan of reachable memory at exit | negligible | leaks (enabled with ASan on Linux) |
| UBSan | compile-time checks | small | signed overflow, bad shifts, misaligned access, … |
| Valgrind memcheck | binary instrumentation, no recompile | tens of times | heap overflows, use after free, leaks, uninitialized reads |

Valgrind needs no recompilation and tracks uninitialized values; ASan
is far faster and also checks stack and global arrays. Neither proves a
program correct: they see only the errors a test run executes.

#### Exercises

**Exercise 7.21.** Write the shadow bytes of `malloc(20)` and `malloc(8)`.

<details><summary>Answer</summary>

`malloc(20)`: `00 00 04` (two full granules, then 4 valid bytes).
`malloc(8)`: `00`. The bytes after each are redzone.

</details>

**Exercise 7.22.** Compute the shadow address of `0x602000000040`.

<details><summary>Answer</summary>

`0x602000000040 >> 3 = 0xc0400000008`; adding `0x7fff8000` gives
`0x0c047fff8008`. Each 8-byte step in the application moves one byte in
the shadow, so this is 6 bytes after Example 7.16's `0x0c047fff8002`,
since `0x40 − 0x10 = 48 = 6 · 8`.

</details>

**Exercise 7.23.** Why does ASan put freed blocks in a quarantine instead
of letting the next `malloc` reuse them at once? What could it miss
without one?

<details><summary>Answer</summary>

Without quarantine, `free(p); q = malloc(same size);` would often return
the same block, and a stale access through `p` would land in `q`'s object,
valid memory as far as the shadow knows. Keeping freed blocks poisoned
makes such accesses hit `fd` shadow bytes. The quarantine is finite, so a
use long after the free can still be missed.

</details>

## 7.3 Inside malloc

This sub chapter looks at glibc's allocator, *ptmalloc2*, the one behind
`malloc` on most Linux systems, and then builds a toy allocator with the
same skeleton. A caveat about method: the book's example program runs
under AddressSanitizer, which replaces glibc's `malloc`. The glibc numbers
below were measured on an unsanitized build (glibc 2.39, x86-64) with
`malloc_usable_size` and pointer differences; the program recomputes them
from glibc's formulas and checks the two against each other.

### 7.3.1 glibc's Chunks, Bins and Arenas

The hotel ledger of [§7.1.2](07-dynamic-memory.md#712-the-allocation-functions) is not a separate book: glibc writes its
records into the heap itself, next to the blocks they describe.

#### Chunks and Boundary Tags

The heap is a sequence of *chunks*. Each in-use chunk is preceded by an
8-byte *size field*, and the pointer `malloc` returns points just after
it. Chunks are 16-byte aligned with a minimum size of 32 bytes on 64-bit
systems. Since sizes are multiples of 16, the low 3 bits of the size field
are free and hold flags: `PREV_INUSE` (bit 0, the previous chunk is in
use), `IS_MMAPPED` (bit 1) and `NON_MAIN_ARENA` (bit 2).

Before the size field sits a `prev_size` slot, which records the size of
the previous chunk *when that chunk is free*. Together they are *boundary
tags* (Knuth's term): from any chunk, `free` can find both neighbours in
O(1) and merge with them. While the previous chunk is in use, nobody needs
its size, so the `prev_size` slot is lent to that chunk as payload. That
is why a 32-byte chunk holds 24 bytes of data: it lends its own `prev_size`
slot to the previous chunk, spends 8 bytes on its size field, and borrows
the next chunk's `prev_size` slot. The chunk
size for a request of `n` bytes is

    chunk(n) = max(32, (n + 8 + 15) & ~15),     usable(n) = chunk(n) − 8.

**Example 7.18** (Chunk sizes for five requests). The formula against the
measurement ("next block" is the distance between two consecutive
allocations of that size):

```text
--- Example 7.18: Chunk sizes for five requests
malloc(1): usable 24, next block +32
malloc(24): usable 24, next block +32
malloc(25): usable 40, next block +48
malloc(100): usable 104, next block +112
malloc(1000): usable 1000, next block +1008
```

`malloc(100)` therefore consumes 112 bytes, and asking for 25 bytes
instead of 24 costs 16 more. Code must never use the extra usable bytes:
they are an implementation detail, and ASan poisons them.

**Example 7.19** (Decoding size fields). Three size fields read in the
unsanitized measurement, decoded with masks:

```text
--- Example 7.19: Decoding size fields
size field 0x71     -> chunk    112 bytes, PREV_INUSE 1, IS_MMAPPED 0, NON_MAIN_ARENA 0
size field 0x31002  -> chunk 200704 bytes, PREV_INUSE 0, IS_MMAPPED 1, NON_MAIN_ARENA 0
size field 0x30d51  -> chunk 200016 bytes, PREV_INUSE 1, IS_MMAPPED 0, NON_MAIN_ARENA 0
```

The first is `malloc(100)`'s chunk; the other two are the two
`malloc(200000)` calls of Example 7.22. An overflow of even one byte past
`usable` overwrites the next size field: the delayed crash of
Exercise 7.20.

#### The Cost of Small Objects

Because every chunk carries 8 bytes of header and rounds to 16, small
allocations are expensive in relative terms. A 16-byte linked-list node
consumes 32 bytes.

**Example 7.20** (The price of small objects). One thousand 16-byte nodes,
allocated one at a time and as one array:

```text
--- Example 7.20: The price of small objects
1000 separate 16-byte nodes:  32000 bytes of heap (50.0% overhead)
one array of 1000 nodes:      16016 bytes of heap (0.1% overhead)
```

Half of the separately allocated memory is bookkeeping and padding. The
array also wins on speed: one call instead of a thousand, and contiguous
elements the cache prefetches, as
[§8.3.2](08-data-structures.md#832-measuring-array-against-list) measures.

#### Bins, the Top Chunk and Arenas

Freed chunks are not returned to the operating system; they are kept in
lists called *bins* and handed out again:

- **tcache**: per-thread singly linked caches of recently freed small
  chunks, by default up to 7 per size class, in 64 classes covering chunk
  sizes from 32 to 1040 bytes (since glibc 2.26). No locking.
- **fastbins**: small chunks (by default up to 128 bytes) kept unmerged
  for quick reuse.
- **unsorted, small and large bins**: doubly linked lists. Neighbours are
  coalesced via the boundary tags when a chunk is freed, and large bins
  are sorted by size for best fit.
- The **top chunk** is the free space at the end of the heap, extended
  with `brk`. Requests at or above the **mmap threshold** (128 KiB
  initially, adjusted dynamically) get their own `mmap` and are returned
  to the operating system on `free`.

Each thread contends for an *arena*, a separate heap with its own lock.
glibc creates more arenas under contention, up to 8 per core on 64-bit
systems. Allocators such as jemalloc, tcmalloc and mimalloc use per-thread
or per-CPU caches more aggressively.

**Example 7.21** (Which tcache bin?). The bin index is
`(chunk − 32 + 15) / 16`:

```text
--- Example 7.21: Which tcache bin?
request    1 -> chunk   32 -> tcache bin  0
request   24 -> chunk   32 -> tcache bin  0
request   25 -> chunk   48 -> tcache bin  1
request  100 -> chunk  112 -> tcache bin  5
request 1000 -> chunk 1008 -> tcache bin 61
request 1032 -> chunk 1040 -> tcache bin 63
request 1033 -> chunk 1056 -> too large for the 64 tcache bins
```

A `free` followed by a `malloc` of the same class takes the most recent
chunk off the tcache list without a lock: a few instructions. Under ASan
this reuse is deliberately delayed by the quarantine of [§7.2.3](07-dynamic-memory.md#723-sanitizers-and-valgrind).

**Example 7.22** (Where 200,000 bytes come from). An mmapped chunk is the
heap chunk size plus 8, rounded up to whole 4096-byte pages, with 16 bytes
of header; when such a chunk is freed, glibc raises the threshold to its
size, so that a program that repeatedly allocates and frees large blocks
stops paying for system calls:

```text
--- Example 7.22: Where 200,000 bytes come from
malloc(200000), threshold 131072: mmap, chunk 200704 bytes (49 pages), usable 200688
free() unmaps it and raises the threshold to 200704
malloc(200000) again: heap, chunk 200016 bytes, usable 200008
```

The measured usable sizes, 200688 and then 200008, confirm both paths.
The threshold stops growing at 32 MiB on 64-bit systems.

**Example 7.23** (How many arenas?). The default arena limit:

```text
--- Example 7.23: How many arenas?
cores  1 -> at most   8 arenas
cores  4 -> at most  32 arenas
cores 16 -> at most 128 arenas
```

`mallopt(M_ARENA_MAX, …)` changes the limit. More arenas mean less lock
contention but more memory held in partially used heaps.

#### Exercises

**Exercise 7.24.** Predict the usable size and chunk size of `malloc(40)`,
`malloc(120)` and `malloc(1033)`.

<details><summary>Answer</summary>

Chunks of 48, 128 and 1056 bytes; usable sizes 40, 120 and 1048. These
match the unsanitized measurement. Note that 40 and 120 fit exactly:
`n + 8` is a multiple of 16.

</details>

**Exercise 7.25.** Decode the size field `0x421`.

<details><summary>Answer</summary>

`0x421 & ~7 = 0x420 = 1056` bytes; bit 0 is set, so the previous chunk is
in use; it is neither mmapped nor in a secondary arena. It is the chunk of
`malloc(1033)`.

</details>

**Exercise 7.26.** A doubly linked node holds an `int` key and two
pointers. What is its size on LP64, and how much heap do 1000 separately
allocated nodes consume? What if a 1-byte field is added?

<details><summary>Answer</summary>

`4 + 4` (padding) `+ 8 + 8 = 24` bytes ([Chapter 6](06-structs-enums-unions.md)'s padding rules), so
each chunk is 32 bytes and 1000 nodes consume 32,000 bytes. A 1-byte field
placed after the key fits into the padding, keeping the size at 24; placed
at the end it makes the struct 32 bytes, and `malloc(32)` takes a 48-byte
chunk.

</details>

**Exercise 7.27.** Which tcache bin serves `malloc(500)`? Where does
`malloc(300000)` come from on a fresh process, and what is its usable
size?

<details><summary>Answer</summary>

`malloc(500)`: chunk `(500 + 23) & ~15 = 512`, bin `(512 − 32 + 15)/16 =
30`, usable 504. `malloc(300000)` is above the 128 KiB threshold, so it is
mmapped: heap chunk size 300016, plus 8, rounded up to 74 pages = 303,104
bytes, usable 303,088 (measured: 303088).

</details>

### 7.3.2 A Toy First-Fit Allocator

The best way to understand an allocator is to write one. The toy below has
glibc's skeleton in under fifty lines: 16-byte headers, 16-byte rounding,
splitting on allocation, and coalescing on free. It manages a single
4096-byte *arena*.

#### Headers, Rounding and Splitting

Each block starts with a header holding the payload size and a free flag,
both `size_t` so that the header is 16 bytes and payloads stay 16-aligned:

```c
typedef struct {
    size_t size;      /* payload bytes after this header */
    size_t free;      /* 1 = free; size_t keeps the header 16 bytes */
} BlockHeader;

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
```

`blk_next` steps over a header and its payload to the next header, the
pointer arithmetic of [§5.2.1](05-pointers.md#521-arithmetic-scales-by-the-pointed-to-type)
done in bytes through `unsigned char *`.
The search is *first fit*: take the first free block that is large
enough. If the block is larger than needed by at least a header plus 16
bytes, it is *split*, and the remainder becomes a new free block.
Initially the arena is one free block of `4096 − 16 = 4080` bytes.

**Example 7.24** (Three allocations in a fresh arena).

```text
--- Example 7.24: Three allocations in a fresh arena
alloc 100/200/100 -> payload offsets 16, 144, 368
rounded sizes 112, 208, 112; each preceded by a 16-byte header
remaining free block: 3600 bytes at header offset 480
```

The offsets follow from the layout: `16`, then `16 + 112 + 16 = 144`, then
`144 + 208 + 16 = 368`; the last payload ends at 480, and the remaining
`4096 − 480 − 16 = 3600` bytes form the free tail.

#### First Fit and Coalescing

`arena_free` marks the block free and then merges every run of adjacent
free blocks into one (*coalescing*). Without coalescing, the arena would
decay into ever smaller fragments.

```c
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
```

This version rescans the whole arena, which is O(number of blocks); glibc
does the same job in O(1) using the boundary tags (Exercise 7.30).

**Example 7.25** (First fit reuses a hole, freeing merges neighbours).

```text
--- Example 7.25: First fit reuses a hole, freeing merges neighbours
free(b); d = alloc(150): d == b (offset 144)
the 208-byte hole split into 160 for d and a free 32-byte remainder
after freeing everything: 1 block, 4080 bytes free
```

The 150-byte request rounds to 160, and the first hole that fits is the
one `b` left behind. Since `208 ≥ 160 + 16 + 16`, it splits, leaving
`208 − 160 − 16 = 32` free bytes. Once everything is freed, coalescing
restores the single 4080-byte block.

#### Fragmentation

Two kinds of waste appear. *Internal fragmentation* is space inside a
block that the request did not ask for: rounding 150 up to 160 wastes 10.
*External fragmentation* is free space split into pieces too small to use.

**Example 7.26** (External fragmentation). Repeating the sequence and then
freeing `a`:

```text
--- Example 7.26: External fragmentation
after free(a): 5 blocks, 3744 bytes free, largest hole 3600
alloc(3744): fails although that many bytes are free
internal fragmentation in the live blocks d and c: 22 bytes of rounding
```

The free bytes are `112 + 32 + 3600 = 3744`, but in three holes separated
by the live blocks `d` and `c`. A request for 3744 contiguous bytes fails.
A C allocator cannot fix this by moving blocks, because the program holds
raw pointers into them; garbage-collected languages such as Java can
*compact* the heap because they know where every reference is.

#### Effective Type and Invariants

One subtle point: the arena is obtained from `malloc`, not declared as
`static unsigned char arena[4096]`. A declared `unsigned char` array has
that *effective type* for ever (C11 §6.5p6), and storing `BlockHeader`s into it
would break the strict-aliasing rule of §6.5p7
([§6.4.2](06-structs-enums-unions.md#642-effective-type-and-strict-aliasing)). Memory from
`malloc` has no declared type, so its effective type is set by each store:
a `BlockHeader` store makes it a header, and when the user later stores
`double`s into a payload, those bytes become `double`s. Alignment is the
second reason: `malloc` guarantees 16, a plain `unsigned char` array only 1.

**Example 7.27** (Invariants under a random workload). The course's test
sketch asks for random alloc/free sequences with three invariants checked
after each step: the blocks tile the arena exactly, no two adjacent blocks
are both free, and every payload is 16-aligned. A seeded linear
congruential generator drives 2000 steps over 32 slots:

```text
--- Example 7.27: Invariants under a random workload
2000 random steps (seed 12345): every step tiled the arena with no adjacent free blocks: yes
arena alignment: 16; after freeing the survivors: 1 block
```

The fixed seed makes any failure reproducible.

#### Exercises

**Exercise 7.28.** In a fresh arena, what payload offsets do
`arena_alloc(1)` and then `arena_alloc(17)` return?

<details><summary>Answer</summary>

16 and 48. The first request rounds to 16, so its payload spans 16 to 31;
the second header occupies 32 to 47, and its payload (rounded to 32)
starts at 48.

</details>

**Exercise 7.29.** In the state of Example 7.26 (holes of 112, 32 and 3600
bytes, in address order), where does `arena_alloc(30)` go under first
fit? Where would *best fit* put it?

<details><summary>Answer</summary>

The request rounds to 32. First fit takes the first hole, `a`'s 112
bytes at offset 16, and splits it, leaving a 64-byte hole
(`112 − 32 − 16`); the arena then has 6 blocks and holes of 64, 32 and
3600 bytes. Best fit takes the 32-byte hole exactly, leaving the 112-byte
hole intact. Best fit wastes less here; first fit is faster.

</details>

**Exercise 7.30.** Extend the toy allocator with a footer (boundary tag)
so that `free` coalesces with the *previous* block in O(1) instead of
rescanning the arena.

<details><summary>Answer</summary>

Store the size at the end of each block too. `free` reads the word just
before its header to find the previous block's size, and from it the
previous header; if that block is free, merge. Merge with the next block
through `blk_next`. As in glibc, the footer is needed only while a block
is free.

</details>

## 7.4 Growable Arrays

Python's `list`, C++'s `std::vector` and Java's `ArrayList` share one
design: a heap buffer with spare room at the end, enlarged by a constant
*factor* whenever it fills. The course's `IntVector` is that design in
C. This sub chapter reads its code, proves that appends cost O(1) on
average, and asks which growth factor is best.

### 7.4.1 The IntVector

The struct holds the buffer plus two counts: `size`, the slots in use, and
`capacity`, the slots allocated.

#### Size and Capacity

```c
typedef struct {
    int *data;
    size_t size;
    size_t capacity;
} IntVector;

static bool vec_push(IntVector *v, int value)
{
    if (v->size == v->capacity) {
        size_t new_capacity = (v->capacity == 0) ? 4 : v->capacity * 2;
        int *new_data = realloc(v->data, new_capacity * sizeof *new_data);
        if (new_data == NULL) {
            return false;
        }
        v->data = new_data;
        v->capacity = new_capacity;
    }
    v->data[v->size++] = value;
    return true;
}
```

Compare a bookshelf. Buying a shelf with exactly one more slot every time
you buy a book means moving every book, every time. Buying a shelf twice
as large when the old one is full means moving books rarely, at the price
of some empty slots.

**Example 7.28** (Ten squares). The course's demo pushes `1, 4, …, 100`:

```text
--- Example 7.28: Ten squares
vector of squares (size 10, capacity 16): [1, 4, 9, 16, 25, 36, 49, 64, 81, 100]
vec_get(&v, 3) = 16
capacity went 0 -> 4 -> 8 -> 16 (3 reallocations)
```

Ten pushes cost three reallocations, and six slots stand empty.

#### The realloc Temporary

The result of `realloc` goes into `new_data`, not straight into
`v->data`. The tempting one-liner is a leak:

```c
v->data = realloc(v->data, new_capacity * sizeof *v->data);   /* WRONG */
```

If `realloc` fails, it returns `NULL` and leaves the old block alive
(C11 §7.22.3.5p3); the assignment then overwrites the only pointer to that
block, which can never be freed, and the vector has lost its contents.

**Example 7.29** (A failing realloc leaves the vector intact). A copy of
`vec_push` calls `realloc` through a function pointer, which the test
replaces with one that always fails:

```text
--- Example 7.29: A failing realloc leaves the vector intact
pushed 1..4: size 4, capacity 4
push 5 with a failing realloc: false; size 4, capacity 4, contents 1 2 3 4
push 5 with the real realloc:  true; size 5, capacity 8
```

The failed push reports `false` and changes nothing; the retry succeeds.
This is the course's `vec_oom` test.

#### Bounds Checks

`vec_get` checks `index >= v->size` and aborts with a message, because a
silent out-of-bounds read would return garbage, and a write could corrupt
the heap. The bound is `size`, not `capacity`: slots beyond `size` are
allocated but hold no values. A library may prefer to report the error:

```c
static bool vec_try_get(const IntVector *v, size_t index, int *out)
{
    if (index >= v->size) {
        return false;
    }
    *out = v->data[index];
    return true;
}
```

**Example 7.30** (A non-aborting bounds check).

```text
--- Example 7.30: A non-aborting bounds check
vec_try_get(&v, 2): true, value 30
vec_try_get(&v, 3): false, out unchanged (-1); size is 3, capacity 4
```

Index 3 is inside the allocation (capacity 4), so ASan would not object to
reading it, but it lies outside the vector's logical contents.

#### Exercises

**Exercise 7.31.** What is the capacity after 1, 4, 5, 17 and 100
pushes?

<details><summary>Answer</summary>

4, 4, 8, 32, 128: the capacity is the smallest of 4, 8, 16, … that is at
least the size.

</details>

**Exercise 7.32.** Write `bool vec_reserve(IntVector *v, size_t n)`,
which ensures `capacity >= n` with a single `realloc`.

<details><summary>Answer</summary>

```c
bool vec_reserve(IntVector *v, size_t n)
{
    if (n <= v->capacity) return true;
    if (n > SIZE_MAX / sizeof *v->data) return false;   /* size overflow */
    int *p = realloc(v->data, n * sizeof *p);
    if (p == NULL) return false;
    v->data = p;
    v->capacity = n;
    return true;
}
```

Reserving before a known number of pushes avoids every intermediate copy.

</details>

**Exercise 7.33.** Why does `vec_get` abort instead of returning 0 for a
bad index?

<details><summary>Answer</summary>

A bad index is a bug, and 0 is a valid element, so the caller could not
tell the error from data and would carry on with a wrong answer. Aborting
makes the bug visible at its source. `vec_try_get` suits bad indices that
are expected input rather than bugs.

</details>

### 7.4.2 Amortized Cost and Growth Policy

The push that grows a full vector of a million elements copies them
all, yet the *average* cost over any sequence of pushes is constant.
Costs averaged over a worst-case sequence are called *amortized*
(Tarjan, 1985).

#### Counting Copies and the Potential Function

Let a push cost 1, plus `size` element copies when the vector grows. With
doubling from 4, the copies made while reaching capacity `cap` are

    4 + 8 + … + cap/2 = cap − 4 < cap ≤ 2n,

because a growth to `cap` happens only after `cap/2` elements were
pushed. So `n` pushes cost less than `3n`.

**Example 7.31** (A million pushes).

```text
--- Example 7.31: A million pushes
vec_push x 10^6: 19 reallocations, final capacity 1048576
elements copied by realloc: 1048572 = 4 + 8 + ... + 524288 (1.05 per push)
```

The capacities are 4, 8, …, 2²⁰: 19 reallocations.

The same bound follows from a *potential function*, a bank account into
which cheap operations pay ahead for expensive ones. Use

    Φ = 2·size − capacity      (≥ 0 once the vector is at least half full)

and define the amortized cost as the actual cost plus `ΔΦ`.

- A push with no growth: actual cost 1, `ΔΦ = +2`, amortized cost 3.
- A push that grows: before it, `size = cap`, so `Φ = cap`. The actual
  cost is `cap` copies + 1. After it, `size = cap + 1` and capacity is
  `2cap`, so `Φ = 2`. `ΔΦ = 2 − cap`, and the amortized cost is
  `cap + 1 + 2 − cap = 3`.

Summing, the `ΔΦ` terms telescope: total actual cost = total amortized
cost `+ Φ₀ − Φ_n`, so `n` pushes cost at most `3n + Φ₀` whenever
`Φ_n ≥ 0`, which holds for every `n ≥ 2`: **O(1) amortized**. The first
push is the exception: it grows the empty vector to capacity 4 with no
copies, and `Φ` drops from 0 to −2, so its amortized cost is −1.
Exactly, the total is `−1 + 3(n − 1) − Φ_n = 3n − 4 − Φ_n`: at most
`3n − 4` for `n ≥ 2`, and never more than `3n + 2`, since `Φ_n ≥ −2`.

**Example 7.32** (The potential function at work).

```text
--- Example 7.32: The potential function at work
push 1: actual cost 1, Phi goes 0 -> -2, amortized cost -1
pushes 2 .. 10^6: amortized cost exactly 3 every time
total actual cost 2048572 <= 3n + 2 = 3000002; final Phi = 951424
```

The total actual cost is `n + 1048572 = 2048572`, which equals
`−1 + 3(n − 1) − 951424`, the telescoped sum.

#### Growth Factors and the Golden Ratio

For a general factor `g`, the copies form a geometric series dominated by
its last term, about `cap/(g − 1)`. Since `cap/n` lies between 1 and `g`,
the copies per push lie between about `1/(g − 1)` and `g/(g − 1)`: between
1 and 2 for doubling, between 2 and 3 for 1.5×. The ratio does not
converge; it oscillates within that band, reaching the low end when `n`
lands just below a capacity. Additive growth,
`cap += k`, copies `k(1 + 2 + … + (m − 1)) ≈ n²/(2k)` elements for
`m = n/k` growths: quadratic.

**Example 7.33** (Three growth policies). Counting copies for 10⁶ pushes:

```text
--- Example 7.33: Three growth policies
growth x2  :      1048572 element copies (     1.05 per push), final capacity 1048576
growth x1.5:      2099747 element copies (     2.10 per push), final capacity 1049869
growth +16 :  31249500000 element copies ( 31249.50 per push), final capacity 1000000
```

The ratios 1.05 and 2.10 sit near the low ends 1 and 2, because
n = 10⁶ lands just below a capacity. Additive growth does
`16 · 62500 · 62499 / 2 ≈ 31` billion copies for one million pushes.

Why do many libraries (MSVC's `std::vector`, Facebook's folly) pick 1.5
rather than 2? With `g < φ ≈ 1.618`, the sum of the previously freed
buffers eventually exceeds the next request, so a coalescing allocator can
*reuse* that memory. With `g = 2` it never can, since
`1 + 2 + … + 2^{k−1} < 2^k`.

**Example 7.34** (When can freed buffers be reused?). With buffer sizes
`1, g, g², …`, the growth to `g^k` happens while `g^{k−1}` is still live,
so the freed blocks are `1, …, g^{k−2}`. The program finds the first `k`
at which they hold `g^k`, and repeats the search with the integer
capacities of a 1.5× policy started at 4:

```text
--- Example 7.34: When can freed buffers be reused?
g = 1.5: freed blocks first hold the request at growth 5 (8.125 >= 7.594)
g = 1.6: freed blocks first hold the request at growth 8 (43.073 >= 42.950)
g = 2.0: never within 200 growths (freed sum < half the request)
course-style x1.5 from 4: growing 13 -> 19, the freed 4 + 6 + 9 = 19 suffice
```

The closer `g` comes to φ, the longer the wait. The model assumes the
freed blocks are adjacent and coalesced, which a real heap only
approximates.

#### Guarding Sizes and Shrinking

Every allocation size is a product, and `size_t` arithmetic is modular
(C11 §6.2.5p9, [§1.3.3](01-fundamentals.md#133-overflow)). `malloc(n * sizeof(int))` with a huge `n` wraps modulo 2⁶⁴ to
a small number; the allocation succeeds and the following writes overflow
the heap. `calloc` must check the product itself (glibc does), and
`reallocarray` (glibc 2.26, BSD) adds the check to `realloc`. In your own
code, test before multiplying, or use GCC's `__builtin_mul_overflow`
(C23 standardizes it as `ckd_mul`):

```c
static bool checked_mul(size_t a, size_t b, size_t *out)
{
    if (b != 0 && a > SIZE_MAX / b) {
        return false;
    }
    *out = a * b;
    return true;
}
```

**Example 7.35** (A wrapped request).

```text
--- Example 7.35: A wrapped request
(SIZE_MAX/2 + 2) * sizeof(int) wraps to 4 bytes
checked_mul(SIZE_MAX/2 + 2, 4): refused
checked_mul(1000000, 4): accepted, 4000000 bytes
__builtin_mul_overflow agrees: yes
```

With `n = 2⁶³ + 1`, the product is `2⁶⁵ + 4 ≡ 4 (mod 2⁶⁴)`.

A vector that also supports `pop` may shrink, but the trigger matters. If
it halves when `size` falls to `cap/2`, a sequence alternating push and
pop at the boundary grows and shrinks every time.

**Example 7.36** (Shrink at a quarter, not a half).

```text
--- Example 7.36: Shrink at a quarter, not a half
start full at size 1024, then push, pop, push, pop, ... (1000 operations)
shrink when size == cap/2: 1024000 element copies (1024.0 per operation)
shrink when size == cap/4:    1024 element copies (   1.0 per operation)
```

Shrinking at `cap/4` leaves a gap that only Θ(cap) operations can cross,
which restores O(1) amortized cost.

#### Exercises

**Exercise 7.34.** How many reallocations and element copies do 1000
pushes cause?

<details><summary>Answer</summary>

Capacities 4, 8, …, 1024: 9 reallocations, and `4 + 8 + … + 512 =
1024 − 4 = 1020` copies.

</details>

**Exercise 7.35.** Show that additive growth `cap += 16` copies exactly
`16 · m(m − 1)/2` elements for `n = 16m` pushes, and compare with
`n²/(2k)` for `n = 10⁶`.

<details><summary>Answer</summary>

Growth number `j` (from 0) copies the `16j` elements present, so the total
is `16(0 + 1 + … + (m − 1)) = 16m(m − 1)/2`. With `m = 62500`:
31,249,500,000, against `n²/32 = 3.125 · 10¹⁰`, a ratio of 0.99998.

</details>

**Exercise 7.36.** Prove the golden-ratio claim: with growth factor `g`,
freed blocks `1, g, …, g^{k−2}` can hold `g^k` for large `k` if and only
if `g < φ`.

<details><summary>Answer</summary>

The freed blocks sum to `(g^{k−1} − 1)/(g − 1)`. Divide by `g^k` and let
`k → ∞`: the ratio tends to `1/(g(g − 1))`, which exceeds 1 exactly when
`g² − g − 1 < 0`, i.e. `g < φ = (1 + √5)/2`. At `g = φ` the ratio tends
to 1 from below and the freed blocks never quite suffice.

</details>

**Exercise 7.37.** Is `malloc(n * sizeof(double))` safe for
`n = 2⁶¹`? Then add `vec_pop` with shrinking at `cap/4`, and show with
`Φ = |2·size − cap|` that it is O(1) amortized.

<details><summary>Answer</summary>

No: `2⁶¹ · 8 = 2⁶⁴ ≡ 0`, so the call is `malloc(0)`, which succeeds with
a non-null pointer on glibc, and every write overflows. For the proof:
just after any resize `Φ ≤ 2` (`size ≈ cap/2`). Before a growth `size = cap`
gives `Φ = cap`; before a shrink `size = cap/4` gives `Φ = cap/2`. Each
pays for the `size` elements copied, while ordinary pushes and pops change
`Φ` by at most 2.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd ed., Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages — C*, International Organization for Standardization, 2011.
- R. C. Seacord, *Effective C: An Introduction to Professional C Programming*, 2nd ed., No Starch Press, 2024.
- D. E. Knuth, *The Art of Computer Programming, Volume 1: Fundamental Algorithms*, 3rd ed., Addison-Wesley, 1997.
- P. R. Wilson, M. S. Johnstone, M. Neely and D. Boles, *Dynamic Storage Allocation: A Survey and Critical Review*, International Workshop on Memory Management, Springer, 1995.
- R. E. Tarjan, *Amortized Computational Complexity*, SIAM Journal on Algebraic and Discrete Methods, 1985.
- T. H. Cormen, C. E. Leiserson, R. L. Rivest and C. Stein, *Introduction to Algorithms*, 3rd ed., MIT Press, 2009.
- K. Serebryany, D. Bruening, A. Potapenko and D. Vyukov, *AddressSanitizer: A Fast Address Sanity Checker*, USENIX Annual Technical Conference, 2012.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat, 2007.
