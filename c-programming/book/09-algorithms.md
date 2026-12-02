# Chapter 9 — Algorithms: Searching and Sorting

Most programs spend a surprising share of their time on two questions:
*is this value here?* and *put these values in order*. A compiler looks
up identifiers in a symbol table, a database walks a sorted index, a
physics code sorts particles by grid cell so that neighbours sit together
in memory. The course's Chapter 9 answers both questions with eight
small functions in `main.c`: `linear_search` and `binary_search_int`,
`bubble_sort`, `selection_sort`, `insertion_sort` and `merge_sort`, and
the comparators `compare_ints_asc` and `compare_ints_desc` for the
standard library's `qsort`.

Counting is the method of the chapter. Instead of timing programs, we
instrument copies of the course functions to count comparisons, swaps
and shifts, and check that each copy gives exactly the original's
result. Counts are deterministic, and they turn "O(n²) versus
O(n log n)" into numbers you can verify. They also lead to three deep
results: the number of *inversions* in an array is precisely the work
insertion sort does; no sort that only compares elements can beat
`⌈log₂ n!⌉` comparisons in the worst case; and merge sort comes close to
that bound. For eight elements the bound is 16 and the course's merge
sort needs 17, which the chapter confirms on all 40,320 orderings.

C adds its own lessons. The midpoint of a binary search can overflow. A
comparator written `return x - y;` is undefined behaviour for some
inputs and breaks the ordering `qsort` relies on; in 2024 such a
comparator was shown to make glibc's `qsort` corrupt memory. After this
chapter you can write and prove a binary search, choose a sort
for a given workload and say why, count inversions, write a comparator
that obeys the C standard's contract, test that contract automatically,
and explain where the `n log n` comes from.

The chapter leans on earlier ones: arrays and their decay from
[§3.2.2](03-arrays-strings.md#322-array-parameters), `swap` from
[§5.1.2](05-pointers.md#512-pass-by-value-and-the-swap-function),
function pointers from [§5.4.1](05-pointers.md#541-functions-as-values),
the `Student` struct from [Chapter 6](06-structs-enums-unions.md),
`malloc` from [§7.1.2](07-dynamic-memory.md#712-the-allocation-functions),
and the binary search tree of
[§8.4.1](08-data-structures.md#841-binary-search-trees), the linked
cousin of binary search on an array.
[§12.4.1](12-advanced-topics.md#1241-type-erasure-with-void--and-memcpy)
returns to `void *` generic code, of which `qsort` is the standard
library's most famous example.

## 9.1 Searching

Searching shows the chapter's central trade-off in its purest form:
unordered data can only be scanned, while sorted data can be searched in
logarithmic time. Sorting is paid for once and repaid on every query.

### 9.1.1 Linear Search

The first search function assumes nothing about its input, which
makes it the slowest and the most widely applicable.

#### The Contract of a Search Function

A *search function* takes a collection and a *target* value and reports
whether, and where, the target occurs. Before reading any code it pays to
write the *contract*: what the function promises, given what. The
course's version is

```c
static long linear_search(const int *arr, size_t len, int target)
{
    for (size_t i = 0; i < len; i++) {
        if (arr[i] == target) return (long)i;
    }
    return -1;
}
```

`const int *arr` points to the first element (an array argument decays
to a pointer, as [§3.2.2](03-arrays-strings.md#322-array-parameters)
explained), and `const` promises not to modify
the elements. `size_t len` carries the length separately, because a
pointer does not know how many elements follow it. The return type is the
signed `long`, so that it can hold every index *and* the sentinel −1 for
"not found". Other idioms return `len` for "not found" (C++'s
`std::find`) or a pointer that is `NULL` when nothing matches, as the
standard library's `bsearch` does.

The loop returns at the *first* match, so the contract is: "returns the
smallest index `i` with `arr[i] == target`, or −1 if there is none".
Python's `list.index` has the same contract but raises `ValueError`
instead. C has no exceptions, so the error travels back in the return
value and the caller must check it: indexing with an unchecked −1 is
undefined behaviour (C11 §6.5.6p8).

**Example 9.1** (linear_search on unsorted data). The demonstration
array of `demo_searching` is `{12, 5, 8, 30, 2, 19}`. The program asks
for a value in the middle, a value that is absent, the first and last
elements, and a value that occurs twice:

```text
--- Example 9.1: linear_search on unsorted data
data              : [12, 5, 8, 30, 2, 19]
linear_search(30) -> 3
linear_search(99) -> -1
linear_search(12) -> 0   (first element)
linear_search(19) -> 5   (last element)
in {4, 7, 4, 7}, linear_search(7) -> 1   (first match wins)
```

These are the cases to test in any search: the first element (a loop
that starts at 1 fails), the last (a condition `i < len - 1` fails), an
absent value, and a duplicate, which pins down *which* match the
contract promises.

#### Cost: Counting Comparisons

The cost of a search is measured in *comparisons*, evaluations of
`arr[i] == target`. If the target is at index `k`, linear search makes
`k + 1` of them. If it is absent, it must make `n`, because no
unexamined element can be ruled out.

If every position is equally likely to hold the target, the *average*
cost of a successful search is

    (1 + 2 + ⋯ + n) / n = n(n + 1) / (2n) = (n + 1) / 2.

On average the search walks halfway. Both cases are `O(n)`: doubling
the data doubles the work.

**Example 9.2** (counting the comparisons of a linear search). A copy
of `linear_search` that counts its comparisons, and is checked to return
the course function's index, searches 1000 distinct values for each of
them in turn, then for an absent value.

```text
--- Example 9.2: counting the comparisons of a linear search
n = 1000, target present at each position in turn:
  mean comparisons 500.5   worst 1000
target absent: 1000 comparisons, result -1
```

The mean is exactly `(n + 1)/2 = 500.5`, and the worst case and the miss
both cost `n = 1000`. Linear search is the only correct search for
unsorted data, and for a few dozen elements it is often the fastest:
it reads memory in order, which the hardware prefetcher streams into the
cache ahead of time
([§8.3.1](08-data-structures.md#831-the-memory-hierarchy)), and its
branch is almost perfectly
predictable. For a million elements nothing saves it.

#### Exercises

**Exercise 9.1.** For the six-element array of Example 9.1, compute the
mean number of comparisons of a successful `linear_search`, averaged over
the six targets that are present. Check your answer against the formula.

<details><summary>Answer</summary>

The targets at indices 0 to 5 cost 1, 2, 3, 4, 5 and 6 comparisons, so
the mean is `21/6 = 3.5`, which equals `(n + 1)/2` for `n = 6`.

</details>

**Exercise 9.2.** Write `long linear_search_last(const int *arr, size_t
len, int target)`, which returns the index of the *last* match. Loop
downwards, and make sure the loop terminates when `len` is 0 and does not
evaluate `arr[-1]`.

<details><summary>Answer</summary>

`for (size_t i = len - 1; i >= 0; i--)` never terminates, since an
unsigned `i >= 0` is always true. Test before decrementing:

```c
for (size_t i = len; i-- > 0; )
    if (arr[i] == target) return (long)i;
return -1;
```

The body sees `len − 1` down to 0, and nothing runs when `len == 0`.

</details>

**Exercise 9.3.** A *sentinel* linear search stores the target in an
extra slot at the end of the array, `arr[len] = target`, so that the
inner loop needs no bounds test: `while (arr[i] != target) i++;`. What
does this save per iteration, and what must be true of the array for it
to be legal C?

<details><summary>Answer</summary>

It removes the `i < len` test, leaving one comparison per iteration
instead of two. The array must have room for `len + 1` elements and must
not be `const`. Writing `arr[len]` into an array of exactly `len`
elements is an out-of-bounds store, which AddressSanitizer reports as a
buffer overflow.

</details>

### 9.1.2 Binary Search and Its Invariant

If the data is sorted, one comparison with the middle element rules out
half of it. Repeating the step finds any value in about `log₂ n`
comparisons, and the hard part is getting the details exactly right.

#### Sorted Input and the Half-Open Range

Think of looking up a word in a paper dictionary. Nobody reads from
"aardvark" onwards; you open the book in the middle, see whether the
word comes before or after that page, and throw away the other half.
*Binary search* does exactly this on a sorted array:

```c
static long binary_search_int(const int *arr, size_t len, int target)
{
    size_t lo = 0, hi = len;            /* half-open range [lo, hi) */
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid] == target) return (long)mid;
        if (arr[mid] < target) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    return -1;
}
```

The function is correct only if one statement stays true at the top of
every iteration. Such a statement is called a *loop invariant*:

> If `target` occurs in `arr`, it occurs at some index in `[lo, hi)`.

The notation `[lo, hi)` is a *half-open range*: it includes `lo` and
excludes `hi`, so it contains `hi − lo` elements and is empty exactly
when `lo == hi`. Check the invariant in three steps. At the start,
`[0, len)` is the whole array, so it holds trivially. If
`arr[mid] < target`, then because the array is sorted every element at
or before `mid` is also smaller than the target, so the target can only
be in `[mid + 1, hi)`; setting `lo = mid + 1` keeps the invariant. If
`arr[mid] > target`, every element from `mid` onwards is larger, so
setting `hi = mid` keeps it. When the loop ends, `lo == hi`, the range is
empty, and by the invariant the target is not in the array. And the loop
does end, because `mid` lies in `[lo, hi)`, so each update shrinks the
range by at least one element.

Half-open ranges are the convention of the loop
`for (i = 0; i < n; i++)` of [Chapter 3](03-arrays-strings.md) and of Python's `a[lo:hi]` and
`range(lo, hi)`. The length is `hi − lo` with no `+ 1`, an empty range
is `lo == hi`, and splitting at `mid` gives `[lo, mid)` and `[mid, hi)`
with nothing lost or counted twice. The closed-range version, with
`hi = len − 1` and `hi = mid − 1`, breaks on unsigned indices: for
`len == 0` or `mid == 0` the subtraction wraps to `SIZE_MAX`
(Exercise 9.6). Knuth (1998) traces the first published binary search
to 1946, and the first versions correct for every `n` to Lehmer (1960)
and Bottenbruch (1962), the latter the date Bentley (2000) quotes.

**Example 9.3** (demo_searching and a binary search trace). The course's
`demo_searching` searches the unsorted array linearly, sorts it with
`insertion_sort`, and runs `binary_search_int`. The program calls it and
then traces a copy of the search:

```text
--- Example 9.3: demo_searching and a binary search trace
unsorted data  : [12, 5, 8, 30, 2, 19]
linear_search(30)  -> index 3
linear_search(99)  -> index -1 (not found)
sorted data    : [2, 5, 8, 12, 19, 30]
binary_search(19)  -> index 4
binary_search(3)   -> index -1 (not found)
search 19:
  lo=0 hi=6 mid=3 arr[mid]=12  go right
  lo=4 hi=6 mid=5 arr[mid]=30  go left
  lo=4 hi=5 mid=4 arr[mid]=19  found
search 3:
  lo=0 hi=6 mid=3 arr[mid]=12  go left
  lo=0 hi=3 mid=1 arr[mid]=5  go left
  lo=0 hi=1 mid=0 arr[mid]=2  go right
  lo=1 hi=1  empty range, not found
```

After three probes for 3 the range `[1, 1)` is empty: 3 would have to
sit between `arr[0] = 2` and `arr[1] = 5`, and nothing is there. The
final `lo = 1` is exactly where 3 would be inserted, an observation that
[§9.1.3](#913-searching-in-practice-bsearch-and-lower-bounds) builds on.

#### Why log₂ n Steps

Each probe that does not find the target replaces a range of `r`
elements by one of at most `⌊r/2⌋` elements. (With `mid = lo + r/2`, the
left part `[lo, mid)` has `⌊r/2⌋` elements and the right part
`[mid + 1, hi)` has `r − ⌊r/2⌋ − 1 ≤ ⌊r/2⌋`.) Starting from `n`, the
range sizes after successive probes are at most `n`, `⌊n/2⌋`, `⌊n/4⌋`,
and so on, and the range becomes empty after the probe made when it had
one element. That takes `⌊log₂ n⌋ + 1` probes at most, whether the search
succeeds or not.

Binary search is a game of twenty questions: each answer halves the
candidates, so a million positions need about `log₂ 10⁶ ≈ 20`. The
sorted array is an implicit, perfectly balanced binary search tree, with
`arr[mid]` as its root.

**Example 9.4** (the worst case of binary search is ⌊log₂ n⌋ + 1 probes).
For several sizes `n` the program fills an array with the odd numbers
`1, 3, 5, …`, searches for every element (hits) and for every even number
from 0 to `2n` (misses, one for each of the `n + 1` gaps), and records
the largest number of loop iterations:

```text
--- Example 9.4: the worst case of binary search is floor(log2 n) + 1 probes
        n   worst probes (hit)   worst probes (miss)   floor(log2 n)+1
        1                    1                     1                 1
        2                    2                     2                 2
        3                    2                     2                 2
        7                    3                     3                 3
        8                    4                     4                 4
     1000                   10                    10                10
  1000000                   20                    20                20
```

Every row matches the formula. Seven elements form a perfect tree of
depth 3, and the eighth needs a fourth level. Over a million elements,
linear search averages 500,000 comparisons and binary search needs at
most 20. The count hides one hardware cost: the first probes land
megabytes apart, so each is likely to miss the cache, which is one
reason databases use B-trees, with many keys per node, instead.

#### The Midpoint Overflow

The midpoint is written `lo + (hi - lo) / 2`, not the obvious
`(lo + hi) / 2`. In 2006 Joshua Bloch reported that the binary search in
the Java library, and the one in Bentley's *Programming Pearls* it came
from, computed `(low + high) / 2` with 32-bit `int` indices. For arrays
of more than about 2³⁰ elements the sum can exceed
`INT_MAX = 2³¹ − 1` and wrap to a negative index. The bug had sat in the
library for years before anyone had an array big enough to trigger it.

In C, if `lo` and `hi` are `int`, the overflow of `lo + hi` is
*undefined behaviour* (C11 §6.5p5; see
[§1.3.3](01-fundamentals.md#133-overflow)): the standard places no
requirement on the program, and an optimizer may assume it never
happens. If they are
unsigned, as `size_t` is, the sum is reduced modulo `2^N` (§6.2.5p9):
defined, but the "midpoint" lands below `lo`. The form
`lo + (hi - lo) / 2` never overflows, because `hi − lo` fits whenever
`hi` does and `lo` plus half of it is at most `hi`.

**Example 9.5** (the (lo + hi) / 2 overflow). The example program must
not execute signed overflow (UBSan would abort it), so it computes the
true sum in `long long` and converts it to 32 bits, which reproduces the
hardware's wrapped `add`. Converting an out-of-range value to a signed
type is *implementation-defined* (C11 §6.3.1.3p3), not undefined; GCC
documents reduction modulo `2^32`. The unsigned case uses `uint32_t`.

```text
--- Example 9.5: the (lo + hi) / 2 overflow
int lo = 1500000000, hi = 2000000000, INT_MAX = 2147483647
true lo + hi        = 3500000000  (does not fit in int)
wrapped to 32 bits  = -794967296 -> mid = -397483648
lo + (hi - lo) / 2  = 1750000000
uint32_t lo = 3000000000, hi = 4000000000: (lo + hi) / 2 = 1352516352, lo + (hi - lo) / 2 = 3500000000
```

The wrapped sum is `3,500,000,000 − 2³² = −794,967,296`, giving a
"midpoint" about 400 million elements *before* the array. The unsigned
version gives 1,352,516,352, below `lo = 3×10⁹`. The safe form gives the
correct 1.75×10⁹ and 3.5×10⁹. With 64-bit `size_t` the course's search
could only overflow beyond 2⁶³ elements, so there the safe form is a
habit; with `int` indices it is exactly Bloch's bug.

#### Exercises

**Exercise 9.4.** How many probes does `binary_search_int` need, at
most, on a sorted array of 10⁹ elements? On one of 2³² elements?

<details><summary>Answer</summary>

`⌊log₂ 10⁹⌋ + 1 = 29 + 1 = 30`, since `2²⁹ ≈ 5.4×10⁸ ≤ 10⁹ < 2³⁰`. For
`n = 2³²` the formula gives `32 + 1 = 33`: an exact power of two needs one
probe more than the power, as the rows `n = 8` and `n = 7` of
Example 9.4 show.

</details>

**Exercise 9.5.** Trace `binary_search_int` by hand on the sorted array
`{2, 5, 8, 12, 19, 30}` for the targets 30 and 31. How many probes does
each take, and what are `lo` and `hi` when the search for 31 ends?

<details><summary>Answer</summary>

For 30: `mid = 3` (12 < 30, so `lo = 4`), then `mid = 5`, found: 2 probes,
index 5. For 31: the same two probes, then 30 < 31 gives `lo = 6`, and
the range `[6, 6)` is empty: 2 probes, result −1. The final `lo = 6 = len`
says 31 belongs after the last element.

</details>

**Exercise 9.6.** Find the bug.

```c
long bsearch_closed(const int *arr, size_t len, int target)
{
    size_t lo = 0, hi = len - 1;
    while (lo <= hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid] == target) return (long)mid;
        if (arr[mid] < target) lo = mid + 1; else hi = mid - 1;
    }
    return -1;
}
```

<details><summary>Answer</summary>

There are two, both caused by unsigned wraparound. For `len == 0`,
`hi = len − 1` is `SIZE_MAX`, so the loop runs and reads `arr[mid]` with
`mid` near 2⁶³, outside the (empty) array. And when the target is smaller than
`arr[0]`, the search reaches `mid == 0` and sets `hi = mid − 1 =
SIZE_MAX`; the condition `lo <= hi` stays true and the next probe is out
of bounds. The half-open version of the course has neither problem,
because it never subtracts 1 from an index.

</details>

**Exercise 9.7.** Explain why the course's binary search cannot suffer
from the midpoint overflow on x86-64 Linux even if it used
`(lo + hi) / 2`, and why it is still right to write
`lo + (hi - lo) / 2`.

<details><summary>Answer</summary>

`lo` and `hi` are 64-bit `size_t` values no larger than `len`. An `int`
array of more than 2⁶³ elements would need 2⁶⁵ bytes, far more than any
address space, so `lo + hi < 2⁶⁴` and nothing wraps. The safe form costs
nothing, it is correct for every index type (including 32-bit `int` or
`unsigned` indices, which are common), and it survives the code being
copied into a different context.

</details>

### 9.1.3 Searching in Practice: bsearch and Lower Bounds

Real code rarely writes its own binary search from scratch. The C
library provides a generic one, and the most useful variants return a
*position* rather than a yes/no answer.

#### bsearch from the Standard Library

C11 §7.22.5.1 declares

```c
void *bsearch(const void *key, const void *base, size_t nmemb, size_t size,
              int (*compar)(const void *, const void *));
```

It searches `nmemb` objects of `size` bytes each, starting at `base`,
for one that matches `*key`, and returns a pointer to it or a null
pointer. Not knowing the element type, it calls `compar`, a *callback*
in the sense of [§5.4.1](05-pointers.md#541-functions-as-values), which returns a
negative, zero or positive `int`. The first argument is always `key` and
the second points into the array (C11 §7.22.5p2). The array must be
*partitioned* with respect to the key: elements less than it, then equal,
then greater (C11 §7.22.5.1p3). If several match, "which element is matched
is unspecified".

The course's `compare_ints_asc` already has the right shape, so it can
be reused directly:

```c
int key = 19;
int *p = bsearch(&key, s, ARRAY_LEN(s), sizeof s[0], compare_ints_asc);
if (p != NULL)
    printf("found at index %td\n", p - s);
```

The index comes from pointer subtraction (C11 §6.5.6p9): `p - s` is the
number of elements between the two pointers, of type `ptrdiff_t`, which
`printf` prints with `%td`.

**Example 9.6** (bsearch with the course comparator). The sorted demo
array again:

```text
--- Example 9.6: bsearch with the course comparator
bsearch(19) -> element 4, value 19
bsearch(3)  -> NULL
```

It agrees with `binary_search_int`. `bsearch` works on any type, at the
price of an indirect call per comparison and of type safety: passing
`sizeof(long)` for an `int` array, or the wrong comparator, compiles
silently. `binary_search_int` works only on `int`, but the compiler
checks it and can inline the comparison. That is the general trade-off
of `void *` generic code, which [Chapter 12](12-advanced-topics.md#1241-type-erasure-with-void--and-memcpy) studies.

#### Lower Bound: The First Position Not Less Than the Target

The search for 3 in Example 9.3 ended with `lo = 1`, the position where 3
would be inserted. A search that *always* returns that position is more
useful than one that returns −1. The *lower bound* of a target in a
sorted array is the first index `i` with `arr[i] >= target`, or `len` if
there is none; the *upper bound* is the first index with
`arr[i] > target`. Both are binary searches that never stop early:

```c
static size_t lower_bound(const int *arr, size_t len, int target)
{
    size_t lo = 0, hi = len;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid] < target) lo = mid + 1; else hi = mid;
    }
    return lo;
}
```

The invariant is now different: every element before `lo` is less than
the target, and every element from `hi` onwards is at least the target.
When the range is empty, `lo` is the boundary between the two groups.
`upper_bound` is the same code with `arr[mid] <= target`. Python's
`bisect.bisect_left` and `bisect.bisect_right` are exactly these two
functions, and C++ calls them `std::lower_bound` and `std::upper_bound`.

The pair answers questions the plain search cannot. All copies of a
value occupy `[lower_bound, upper_bound)`, so their count is the
difference. The insertion point that keeps the array sorted is the lower
bound. And a *range query*, "all values in `[a, b)`", is the index range
from `lower_bound(a)` to `lower_bound(b)`.

**Example 9.7** (duplicates: lower_bound and upper_bound). The sorted
array below contains three 2s and two 5s:

```text
--- Example 9.7: duplicates: lower_bound and upper_bound
a                    : [1, 2, 2, 2, 3, 5, 5, 8]
binary_search_int(2) -> 2
lower_bound(2) = 1, upper_bound(2) = 4, count = 3
lower_bound(4) = 5   (where 4 would be inserted)
lower_bound(9) = 8   (past the end)
```

`binary_search_int` returns the *middle* 2, simply because its second
probe landed there. The lower bound gives the first copy, index 1, the
upper bound the first element after the run, index 4, so there are
`4 − 1 = 3` copies. For the absent 4 both bounds are 5, and for 9 the
lower bound is `len = 8`, one past the end: valid to compute and
compare, not to dereference, like the one-past-the-end pointer of
[§5.2.2](05-pointers.md#522-the-bounds-of-an-array).

#### Exercises

**Exercise 9.8.** Use `bsearch` with `compare_ints_asc` to find 12 in
`{2, 5, 8, 12, 19, 30}`. What index does `p - s` give?

<details><summary>Answer</summary>

3. The call is `bsearch(&key, s, 6, sizeof s[0], compare_ints_asc)` with
`int key = 12;`, and `p - s == 3`.

</details>

**Exercise 9.9.** What is wrong with this search of an array of
`struct Entry { int id; double value; }` sorted by `id`, and how do you
fix it?

```c
int cmp(const void *a, const void *b)
{
    const struct Entry *x = a, *y = b;
    return (x->id > y->id) - (x->id < y->id);
}
/* ... */
int wanted_id = 42;
struct Entry *e = bsearch(&wanted_id, entries, n, sizeof entries[0], cmp);
```

<details><summary>Answer</summary>

`bsearch` passes `key` as the *first* argument, and here it points to
an `int`, not a `struct Entry`. Because `id` is at offset 0 the code may
appear to work, but the struct needs the 8-byte alignment of its
`double` and the `int` may not have it, so the conversion of `a` is
undefined (C11 §6.3.2.3p7), and the code breaks as soon as `id` moves.
Write a comparator whose first argument is an `int *`, or pass the
address of a `struct Entry` key.

</details>

**Exercise 9.10.** Using `lower_bound` and `upper_bound`, how many times
do 5 and 4 occur in `{1, 2, 2, 2, 3, 5, 5, 8}`? How many probes does
`lower_bound` make on an array of `n` elements, and does it depend on
whether the target is present?

<details><summary>Answer</summary>

5 occurs `7 − 5 = 2` times and 4 occurs `5 − 5 = 0` times. `lower_bound`
never stops early, so it always makes `⌊log₂ n⌋` or `⌊log₂ n⌋ + 1`
probes, present or not; the course's search can stop after one probe if
it is lucky. Never stopping early costs at most one probe, and it buys a
uniquely defined answer.

</details>

## 9.2 The Quadratic Sorts

To *sort* an array is to permute it so that each element is no greater
than the next. The course's three simple sorts work in place and take
time proportional to `n²` on bad inputs; they differ on good inputs and
in how often they write to memory.

### 9.2.1 Bubble Sort and Selection Sort

Both algorithms grow a sorted region one element per pass. Bubble sort
moves elements by repeated adjacent swaps; selection sort finds each
element's final place first and moves it once.

#### Bubble Sort and the Early Exit

`bubble_sort` walks the array comparing neighbours and swaps any pair that
is out of order:

```c
static void bubble_sort(int *arr, size_t len)
{
    if (len < 2) return;
    bool swapped = true;
    for (size_t pass = 0; swapped && pass < len - 1; pass++) {
        swapped = false;
        for (size_t i = 0; i < len - 1 - pass; i++) {
            if (arr[i] > arr[i + 1]) {
                swap(&arr[i], &arr[i + 1]);
                swapped = true;
            }
        }
    }
}
```

Like a bubble rising in water, the largest value moves to the end in
the first pass, since every comparison it takes part in moves it right.
After pass `p` the last `p + 1` elements are final, so the inner loop
stops at `len − 1 − pass`. The `swapped` flag adds an early exit: a pass
with no swaps proves the array sorted. The guard `if (len < 2)` matters:
for `len == 0`, `len - 1` would wrap to `SIZE_MAX`. The `swap` is the
pointer-based one of [Chapter 5](05-pointers.md#512-pass-by-value-and-the-swap-function).

**Example 9.8** (demo_sorting). The course's `demo_sorting` copies the
same eight values into a work array with `memcpy` before each sort, so
every algorithm starts from identical data:

```text
--- Example 9.8: demo_sorting
original       : [42, 7, 19, 3, 88, 27, 1, 65]
bubble_sort    : [1, 3, 7, 19, 27, 42, 65, 88]
selection_sort : [1, 3, 7, 19, 27, 42, 65, 88]
insertion_sort : [1, 3, 7, 19, 27, 42, 65, 88]
merge_sort     : [1, 3, 7, 19, 27, 42, 65, 88]
qsort (desc)   : [88, 65, 42, 27, 19, 7, 3, 1]
```

All five agree, and the program checks each against a `qsort`
reference; Example 9.31 repeats the test on 2000 values.

**Example 9.9** (bubble sort passes, comparisons and swaps). The
instrumented copy counts passes, comparisons and swaps on the demo array,
on the same values sorted, and on them reversed. The last column is the
number of *inversions*, pairs that are out of order, defined properly in
[§9.2.2](#922-insertion-sort-and-inversions):

```text
--- Example 9.9: bubble sort passes, comparisons and swaps
input       passes  comparisons  swaps  inversions
demo             7           28     14          14
sorted           1            7      0           0
reversed         7           28     28          28
```

On sorted input the early exit stops after one pass of `n − 1 = 7`
comparisons: the best case is linear. The demo input needs all 7 passes,
because the 1 starts at index 6 and a pass moves a small value only one
step left. Such slow small values are called *turtles*; large values,
which race right in one pass, are *rabbits*. The swaps always equal the
inversions, as the next section explains.

#### Selection Sort: Few Writes

`selection_sort` does the opposite trade. For each position `i` it scans
the unsorted suffix for its minimum and swaps that minimum into place:

```c
for (size_t i = 0; i + 1 < len; i++) {
    size_t min_index = i;
    for (size_t j = i + 1; j < len; j++) {
        if (arr[j] < arr[min_index]) min_index = j;
    }
    if (min_index != i) {
        swap(&arr[i], &arr[min_index]);
    }
}
```

Think of a librarian who searches the whole pile for the book that
comes first, shelves it, and repeats: each book moves once. Selection
sort always makes `(n − 1) + ⋯ + 1 = n(n − 1)/2` comparisons, because it
must see the whole suffix to be sure of the minimum, but at most `n − 1`
swaps. The condition `i + 1 < len` is `i < len - 1` written so that it
cannot wrap when `len` is 0.

**Example 9.10** (selection sort: always n(n−1)/2 comparisons, at most
n−1 swaps). For `n = 100` the program sorts an ascending array, a
descending one and a fresh random one (values 0 to 999) with both
instrumented sorts:

```text
--- Example 9.10: selection sort: always n(n-1)/2 comparisons, at most n-1 swaps
n = 100      selection: comparisons  swaps   bubble: comparisons  swaps
sorted                      4950      0                    99      0
reversed                    4950     50                  4950   4950
random                      4950     92                  4929   2636
```

Selection sort's comparisons are 4950 in every row, `100 × 99 / 2`. Its
swaps are 0 on sorted input, 50 on reversed input (each swap exchanges
the two ends of the remaining reversed block, fixing two positions at
once), and 92 on random input. Bubble sort's swaps range from 0 to 4950.

Counting writes matters when writing is expensive: flash memory wears
out after a limited number of erase cycles, and a 4 kB record moved by
value makes each swap a 12 kB copy. With large records the better answer
is to sort an array of *pointers* to them, so that each swap moves 8
bytes.


#### Exercises

**Exercise 9.11.** Prove that bubble sort's swap count equals the number
of pairs `i < j` with `arr[i] > arr[j]`. Use the fact that swapping two
adjacent elements that are out of order changes the relative order of
exactly one pair.

<details><summary>Answer</summary>

Swapping `a[i] > a[i+1]` reverses the order of that one pair and leaves
every other pair's relative order unchanged, because every other element
is either before both or after both. So each swap reduces the count of
out-of-order pairs by exactly one. Bubble sort stops at a sorted array,
which has none, and it never swaps an in-order pair, so it makes exactly
as many swaps as there were out-of-order pairs to begin with.

</details>

**Exercise 9.12.** Predict the number of passes and swaps of
`bubble_sort` on `{2, 3, 4, 5, 1}` and on `{5, 1, 2, 3, 4}`. Which input
holds a turtle and which a rabbit?

<details><summary>Answer</summary>

`{2, 3, 4, 5, 1}`: the 1 is a turtle and moves one step left per pass, so
all 4 passes are needed, with one swap each: 4 passes, 4 swaps.
`{5, 1, 2, 3, 4}`: the 5 is a rabbit and reaches the end in the first
pass (4 swaps); the second pass sees no swaps and exits: 2 passes, 4
swaps. Both have 4 inversions.

</details>

**Exercise 9.13.** A sort is *stable* if equal elements keep their input
order. Show that selection sort is not stable by sorting the records
`(2, a), (2, b), (1, c)` by their number.

<details><summary>Answer</summary>

The first pass finds the minimum `(1, c)` at index 2 and swaps it with
index 0, which sends `(2, a)` to the end: `(1, c), (2, b), (2, a)`. The
second pass changes nothing. The two 2s have changed order. The long-range
swap is what breaks stability; bubble sort only swaps neighbours that are
strictly out of order and is stable.

</details>

**Exercise 9.14.** What do `selection_sort` and `bubble_sort` do on an
array of ten equal values? Count the swaps, passes and comparisons.

<details><summary>Answer</summary>

Both use strict comparisons (`<` and `>`), so equal values are never
exchanged. Selection sort makes 45 comparisons and 0 swaps. Bubble sort
makes one pass of 9 comparisons, sees no swap, and stops. Had either used
`<=` or `>=`, it would swap equal elements needlessly, and bubble sort
would never exit early on such input.

</details>

### 9.2.2 Insertion Sort and Inversions

Insertion sort is the simple sort that professionals actually use, and
the reason is a single number that measures how unsorted an array is.

#### Shifting Instead of Swapping

`insertion_sort` keeps a sorted prefix `arr[0..i)` and inserts
`arr[i]` into it:

```c
static void insertion_sort(int *arr, size_t len)
{
    for (size_t i = 1; i < len; i++) {
        int key = arr[i];
        size_t j = i;
        while (j > 0 && arr[j - 1] > key) {
            arr[j] = arr[j - 1];
            j--;
        }
        arr[j] = key;
    }
}
```

This is how people sort a hand of cards: slide the next card left past
every larger one and drop it into the gap. The code saves the element in
`key`, *shifts* each larger element right (one write, where a swap needs
three), and writes `key` into the hole. The test `j > 0` comes first, and
`&&` stops as soon as the result is known (C11 §6.5.13p4), so
`arr[j - 1]` is never evaluated when `j` is 0. The strict `>` never
moves an element past an equal one, so the sort is stable.

**Example 9.11** (insertion sort, one step at a time). A trace on the
demo array shows each new element inserted into the sorted prefix on its
left, and how many elements it has to pass:

```text
--- Example 9.11: insertion sort, one step at a time
start        : [42, 7, 19, 3, 88, 27, 1, 65]
insert  7 -> [7, 42, 19, 3, 88, 27, 1, 65]  (1 shift)
insert 19 -> [7, 19, 42, 3, 88, 27, 1, 65]  (1 shift)
insert  3 -> [3, 7, 19, 42, 88, 27, 1, 65]  (3 shifts)
insert 88 -> [3, 7, 19, 42, 88, 27, 1, 65]  (0 shifts)
insert 27 -> [3, 7, 19, 27, 42, 88, 1, 65]  (2 shifts)
insert  1 -> [1, 3, 7, 19, 27, 42, 88, 65]  (6 shifts)
insert 65 -> [1, 3, 7, 19, 27, 42, 65, 88]  (1 shift)
total shifts : 14
```

The total, 14, equals bubble sort's 14 swaps in Example 9.9. That is no
coincidence.

**Example 9.12** (100 random values: inversions equal shifts). The
course's theory program draws 100 values from 0 to 999 with a fixed
pseudorandom generator; the example program reproduces the same values
by starting the same generator in the same state. It counts the
inversions by brute force over all `100 × 99/2` pairs, runs the
instrumented insertion sort, and checks the result against the course's
`insertion_sort`:

```text
--- Example 9.12: 100 random values: inversions equal shifts
inversions 2563, insertion-sort shifts 2563
expected n(n-1)/4 = 2475, standard deviation 167.9, z = 0.52
tied pairs among the 100 values: 6
```

#### Inversions: Measuring Disorder

An *inversion* of an array `a` is a pair of positions `i < j` with
`a[i] > a[j]`. The number of inversions `I` measures disorder: 0 for a
sorted array, `n(n − 1)/2` for a reversed one.

Each shift moves `key` past one larger element before it, an adjacent
exchange of an inverted pair. That removes exactly one inversion and
changes no other pair's order, and sorting ends with none, so

    shifts = I.

The count is the same for bubble sort's swaps (Exercise 9.11) and for any
algorithm that only exchanges neighbours. Since such an algorithm can
remove at most one inversion per step, `I` is also a *lower bound* on its
work: no adjacent-swap sort can do better than insertion sort.

In a random permutation each pair is inverted with probability ½, so
the expected count is `n(n − 1)/4`, with standard deviation
`√(n(n − 1)(2n + 5)/72)`, about 168 for `n = 100`. The measured 2563 is
`(2563 − 2475)/168 ≈ 0.52` standard deviations high, an ordinary draw.
Values drawn from 0 to 999 include a few ties (6 pairs here), which can
never be inversions and pull the count down slightly.

**Example 9.13** (nearly sorted input: Θ(n + I)). Insertion sort makes
one comparison per shift, plus one more for each `i` that stops on an
element no larger than `key` (it makes none when `key` reaches the front).
Its running time is therefore `Θ(n + I)`. The notation `Θ` means "grows
exactly as fast as", up to constant factors. The program sorts 1000
values that are sorted except for ten swapped neighbouring pairs, then
the same values reversed:

```text
--- Example 9.13: nearly sorted input: Theta(n + I)
n = 1000          inversions  shifts  comparisons
10 swapped pairs         10      10         1009
reversed             499500  499500       499500
```

Ten inversions cost ten shifts and `999 + 10 = 1009` comparisons: on
nearly sorted data insertion sort is linear. The reversed array has the
maximal 499,500 inversions and costs as much. Nearly sorted data is
common: a log with a few late entries, a particle array re-sorted after
a small time step. That is why hybrid sorts, including Python's Timsort,
use insertion sort for short runs, as does the hybrid of [§9.4.2](#942-choosing-an-algorithm).

#### Exercises

**Exercise 9.15.** Predict the shifts and comparisons of
`insertion_sort` on `{2, 3, 4, 5, 1}`. Compare with bubble sort's passes
in Exercise 9.12.

<details><summary>Answer</summary>

The first three insertions each make one comparison and no shift. The 1
is compared with 5, 4, 3 and 2 and shifts all four, reaching the front:
4 shifts, `3 + 4 = 7` comparisons. Bubble sort needed 4 full passes and
10 comparisons for the same 4 inversions, because its turtle moves one
step per pass.

</details>

**Exercise 9.16.** If an array of `n` distinct values has `I`
inversions, how many does its reversal have? Check with the demo array
of Example 9.9.

<details><summary>Answer</summary>

Every pair is inverted in exactly one of the two orders, so the reversal
has `n(n − 1)/2 − I`. For the demo array, `28 − 14 = 14`.

</details>

**Exercise 9.17.** Find the bug, and say what AddressSanitizer reports
when it triggers:

```c
while (arr[j - 1] > key && j > 0) {
    arr[j] = arr[j - 1];
    j--;
}
```

<details><summary>Answer</summary>

The operands of `&&` are in the wrong order. When `key` is smaller than
everything before it, `j` reaches 0 and `arr[j - 1]` is evaluated before
`j > 0`. With `size_t j` the index is `SIZE_MAX`; on x86-64 the address
arithmetic wraps and the load reads the `int` just before the array.
That is undefined behaviour, and AddressSanitizer reports an invalid
read just before the array, at that line, and aborts.

</details>

**Exercise 9.18.** *Binary insertion sort* finds the insertion point with
`upper_bound` on the sorted prefix instead of a linear scan. How many
comparisons and how many shifts does it make? Why does it keep the sort
stable only if it uses the *upper* bound?

<details><summary>Answer</summary>

Comparisons drop to `O(n log n)`, but the shifts remain `I`. The upper
bound places the new element after the equal elements already in the
prefix, keeping input order; the lower bound would put it before them.

</details>

### 9.2.3 Comparing the Three

Side by side, and against the exact distribution of inversions, the
counts give the complete picture.

#### Comparisons and Writes on Three Inputs

**Example 9.14** (four sorts, three inputs, n = 100). Each cell shows
comparisons / writes, where a write is a swap for bubble and selection
sort, a shift for insertion sort, and an element copy back from the
buffer for merge sort. The random input is the 100 values of
Example 9.12:

```text
--- Example 9.14: four sorts, three inputs, n = 100
comparisons / writes   sorted         reversed       random
bubble (swaps)         99 / 0         4950 / 4950    4949 / 2563
selection (swaps)      4950 / 0       4950 / 50      4950 / 96
insertion (shifts)     99 / 0         4950 / 4950    2655 / 2563
merge (copies)         316 / 672      356 / 672      544 / 672
```

By rows: bubble and insertion sort make the same writes, `I`, but on
random data insertion sort needs 2655 comparisons against 4949, because
it stops each insertion at the right place. Selection sort makes 4950
comparisons in every column and at most 99 swaps. Merge sort (Section
9.3) makes 544 comparisons on random data but copies every element at
every level, 672 copies whatever the input. By columns: on sorted data
bubble and insertion sort win with 99 comparisons; on random data none
of the quadratic sorts comes close to merge sort. "`O(n²)`" hides a
factor of fifty between the best and worst columns.

#### The Distribution of Inversions

How typical were the 2563 inversions of Example 9.12? For small `n` we
can stop sampling and simply enumerate every permutation. The program
steps through all `8! = 40,320` orderings of eight distinct values with
the standard `next_permutation` algorithm (the next ordering in
lexicographic order) and counts each one's inversions.

**Example 9.15** (inversions over all 40320 permutations of 8).

```text
--- Example 9.15: inversions over all 40320 permutations of 8
permutations 40320, mean inversions 14.000, variance 16.333, max 28, sorted ones 1
formulas: n(n-1)/4 = 14.000, n(n-1)(2n+5)/72 = 16.333, n(n-1)/2 = 28
```

The exhaustive mean and variance equal the formulas exactly. Only the
sorted permutation has no inversions, and the reversed one has the
maximum 28. A random permutation is "half reversed" on average, and the
spread is small: the standard deviation is 4.0 against a mean of 14
here, and 168 against 2475 for `n = 100`. The ratio shrinks like
`1/√n`, so on large random inputs insertion sort is reliably quadratic,
close to `n²/4` shifts; only on data *known* to be nearly sorted is it
fast.

#### Exercises

**Exercise 9.19.** In Example 9.14, insertion sort made 2655 comparisons
and 2563 shifts on the random input. Account for the difference of 92
exactly.

<details><summary>Answer</summary>

Each of the 99 insertions makes one comparison more than its shifts,
except when the key is smaller than everything before it: then the loop
stops because `j` reached 0, without a final failing comparison. That
happens once for each new strict minimum after the first element, and
the 100 values contain 7 of them. So comparisons `= 2563 + 99 − 7 =
2655`.

</details>

**Exercise 9.20.** Bubble sort made 4949 comparisons on the random input.
How many passes did it make?

<details><summary>Answer</summary>

Pass `p` (from 0) makes `99 − p` comparisons, so `P` passes make
`99P − P(P − 1)/2`. All 99 passes would make 4950; 98 passes make
`9702 − 4753 = 4949`. The early exit saved exactly one pass, the last.
The turtles of a random array keep bubble sort busy almost to the end.

</details>

**Exercise 9.21.** For a random permutation of 1000 values, give the
expected number of inversions and its standard deviation. About how many
shifts will insertion sort make?

<details><summary>Answer</summary>

Mean `1000 × 999/4 = 249,750`; standard deviation
`√(1000 × 999 × 2005/72) ≈ 5274.4`. The shifts equal the inversions, so
about 250,000 ± 5,000.

</details>

## 9.3 Merge Sort and the Lower Bound

The quadratic sorts fix one inversion at a time. Merge sort escapes that
limit by moving elements over long distances, and its comparison count
comes within a few percent of a bound that no comparison sort can beat.

### 9.3.1 Divide and Conquer

*Divide and conquer* solves a problem by splitting it into smaller
instances of itself, solving those recursively, and combining the
answers. [§2.2.1](02-functions.md#221-thinking-recursively) introduced
recursion with factorials and Euclid's algorithm, and
[§2.2.3](02-functions.md#223-exponential-recursion-and-memoization) with
Fibonacci numbers; merge sort is the first place where recursion buys real speed.

#### Merging Two Sorted Runs

The key operation is `merge`. Given two adjacent sorted *runs*,
`arr[lo..mid)` and `arr[mid..hi)`, it produces their sorted union:

```c
static void merge(int *arr, int *tmp, size_t lo, size_t mid, size_t hi)
{
    size_t i = lo, j = mid, k = lo;
    while (i < mid && j < hi) {
        /* <= keeps equal elements in original order (stable sort) */
        tmp[k++] = (arr[i] <= arr[j]) ? arr[i++] : arr[j++];
    }
    while (i < mid) tmp[k++] = arr[i++];
    while (j < hi)  tmp[k++] = arr[j++];
    memcpy(arr + lo, tmp + lo, (hi - lo) * sizeof *arr);
}
```

Picture two sorted piles of exam papers: take the smaller top sheet,
repeat, and when one pile runs out put the other on the end. Each
comparison outputs one element, so merging runs of lengths `m` and `n`
takes at most `m + n − 1` comparisons, and as few as `min(m, n)`.

**Example 9.16** (merging two sorted runs). The two halves of the demo
array, once sorted, are `{3, 7, 19, 42}` and `{1, 27, 65, 88}`:

```text
--- Example 9.16: merging two sorted runs
compare  3 <=  1 ? no  -> take  1
compare  3 <= 27 ? yes -> take  3
compare  7 <= 27 ? yes -> take  7
compare 19 <= 27 ? yes -> take 19
compare 42 <= 27 ? no  -> take 27
compare 42 <= 65 ? yes -> take 42
left run exhausted; copy the rest: 65 88
merged: [1, 3, 7, 19, 27, 42, 65, 88]
comparisons: 6 (at most 7 = m + n - 1)
```

The program checks the result against the course's own `merge`. Six
comparisons instead of seven, because the left run ran out while 65 and
88 were still waiting.

#### The Recursion and Its Buffer

```c
static void merge_sort_range(int *arr, int *tmp, size_t lo, size_t hi)
{
    if (hi - lo < 2) return;            /* 0 or 1 element: already sorted */
    size_t mid = lo + (hi - lo) / 2;
    merge_sort_range(arr, tmp, lo, mid);
    merge_sort_range(arr, tmp, mid, hi);
    merge(arr, tmp, lo, mid, hi);
}

static bool merge_sort(int *arr, size_t len)
{
    int *tmp = malloc(len * sizeof *tmp);
    if (tmp == NULL) return false;
    merge_sort_range(arr, tmp, 0, len);
    free(tmp);
    return true;
}
```

The ranges and midpoint are those of binary search. The buffer is
allocated *once* and passed down, rather than `n − 1` times inside
`merge`, and an allocation failure is reported to the caller as `false`,
the discipline of
[§7.1.2](07-dynamic-memory.md#712-the-allocation-functions).
(`len * sizeof *tmp` could wrap for an absurd `len`; `calloc` checks
that multiplication.)

**Example 9.17** (the shape of the recursion). The instrumented copy
counts calls to the range function, merges, and the deepest nesting of
calls:

```text
--- Example 9.17: the shape of the recursion
    n   range calls   merges   max depth   buffer bytes
    8            15        7           4             32
 1000          1999      999          11           4000
```

The recursion is a binary tree with `n` one-element leaves and `n − 1`
merges as internal nodes, `2n − 1` calls in all. Its depth is
`⌈log₂ n⌉ + 1` frames, so the stack, the pile of plates of
[§2.2.2](02-functions.md#222-the-call-stack),
holds only a few dozen frames even for a billion elements. The real
memory cost is the buffer, a full second copy of the data.

#### The Recurrence and Its Solution

Let `C(n)` be the comparisons merge sort makes. Sorting the halves costs
`C(⌊n/2⌋) + C(⌈n/2⌉)` and merging costs at most `n − 1`, so the worst
case `W(n)` satisfies

    W(1) = 0,    W(n) = W(⌊n/2⌋) + W(⌈n/2⌉) + n − 1.

For `n = 2^k`, the level that builds runs of length `2m` has `n/(2m)`
merges of at most `2m − 1` comparisons, `n − n/(2m)` in all; summing over
the `k` levels gives `W(n) = nk − (n − 1) = n log₂ n − n + 1`. For
general `n` it is `W(n) = n⌈log₂ n⌉ − 2^{⌈log₂ n⌉} + 1`. On sorted input each merge stops
when the left run (the shorter, or equal) is exhausted, so a power of two
costs only `(n/2) log₂ n`. For a random permutation of `n = 2^k`, merging
two random runs of length `m` costs `2m − 2m/(m + 1)` on average, and
summing over the levels gives the exact expectation
`n log₂ n − n Σ_{j=0}^{k−1} 1/(2^j + 1)`. The sum tends to 1.2645, so a
random input costs about `n log₂ n − 1.26n`.

**Example 9.18** (merge sort comparisons for n = 1024). The program
measures sorted input, a worst-case input built by sending alternate
ranks to the two halves at every level (so that every merge alternates to
the very end), and a seeded random permutation:

```text
--- Example 9.18: merge sort comparisons for n = 1024
sorted input        5120   (n/2) lg n          = 5120
worst-case input    9217   n lg n - n + 1      = 9217
random permutation  8936   expected value      = 8947.2
n lg n = 10240
```

Best and worst cases match their formulas exactly, and the random run
lies 11 below its expectation. Best and worst differ by less than a
factor of two: merge sort has no bad inputs.

#### Exercises

**Exercise 9.22.** Count inversions in `O(n log n)` by instrumenting
`merge`: when the merge takes `arr[j]` from the right run, how many
inversions does that one element resolve? Check your function on the
demo array and on the 100 values of Example 9.12.

<details><summary>Answer</summary>

`mid − i`. Every element still waiting in the left run, `arr[i..mid)`, is
larger than `arr[j]` (otherwise it would have been taken first) and sits
before it in the input. Add `mid − i` to a counter in the `else` branch
and sum over all merges. The counts are 14 and 2563, as in Examples 9.9
and 9.12.

</details>

**Exercise 9.23.** Make `merge_sort` bottom-up: merge runs of width 1,
then 2, 4, and so on, with no recursion. Is it still stable? Does its
comparison count over all permutations of 8 change? What about `n = 5`?

<details><summary>Answer</summary>

It is stable, because it uses the same `merge`. For `n = 8` the runs are
identical to the top-down version (halves of halves), so the counts are
identical: worst 17, mean 15.733. For `n` not a power of two the runs
differ: for `n = 5`, bottom-up merges `(2+2)` then `(4+1)` with worst case
`1 + 1 + 3 + 4 = 9`, while top-down splits `2 | 3` and needs only 8.

</details>

**Exercise 9.24.** How much memory does `merge_sort` need, beyond the
array itself, to sort 10⁸ `int`s? What does it return if that memory is
not available, and what must the caller do?

<details><summary>Answer</summary>

`10⁸ × 4 = 4×10⁸` bytes, 400 MB for the buffer (the stack use is
negligible). If `malloc` fails it returns `false` and leaves the array
untouched, so the caller must check the result and fall back, for example
to an in-place sort.

</details>

**Exercise 9.25.** Using the worst-case formula, how many comparisons
can merge sort make on 1000 elements? Compare with `⌈log₂ 1000!⌉ = 8530`.

<details><summary>Answer</summary>

`⌈log₂ 1000⌉ = 10`, so `W = 1000 × 10 − 1024 + 1 = 8977`, about 5% above
the bound of the next section.

</details>

### 9.3.2 Stability

Sorting rarely deals with bare integers. Records are sorted by a *key*,
one field among several, and then the order of records with equal keys
becomes visible.

#### What Stability Means

A sort is *stable* if elements with equal keys keep their input order.
Stability is a property of the *algorithm*, not the data: an unstable
algorithm may happen to keep ties in order on some input, but nothing
guarantees it. Sort an alphabetical class list by grade with a stable
sort and each grade's students stay alphabetical: the second sort refines
the first. Python guarantees that `sorted` is stable for this reason.

**Example 9.19** (a stable sort keeps ties in input order). The program
sorts eight `(name, grade)` records by grade with a record version of the
course's merge sort, identical except that it compares `.key` fields.
The names are in alphabetical order in the input:

```text
--- Example 9.19: a stable sort keeps ties in input order
input        : Ana:85 Ben:72 Cai:85 Dee:90 Eli:72 Fay:85 Gus:60 Hal:72
merge (<=)   : Gus:60 Ben:72 Eli:72 Hal:72 Ana:85 Cai:85 Fay:85 Dee:90
```

Within each grade, the names are still alphabetical.

#### Why <= Makes the Merge Stable

The course's `merge` compares with `<=`: on a tie it takes from the
*left* run, which came earlier in the input. Every merge preserves the
order of equal elements, so the whole sort does.

**Example 9.20** (the same merge with < instead of <=). Changing that one
character still sorts, but now ties go to the right run first:

```text
--- Example 9.20: the same merge with < instead of <=
merge (<)    : Gus:60 Hal:72 Eli:72 Ben:72 Fay:85 Cai:85 Ana:85 Dee:90
sorted by key: yes, ties in input order: no
```

The 72s come out as Hal, Eli, Ben, reversed. A test on bare integers
cannot detect this bug, since equal integers are indistinguishable; the
course's test plan sorts `(key, original index)` pairs instead.

#### qsort Promises Nothing About Ties

The standard is explicit: "If two elements compare as equal, their order
in the resulting sorted array is unspecified" (C11 §7.22.5.2p4), and an
implementation may change its algorithm between versions. The portable
way to a stable result is to make ties impossible: compare the original
index when the keys are equal.

**Example 9.21** (making qsort stable with a tie-breaking key).

```c
static int cmp_rec_key_then_idx(const void *pa, const void *pb)
{
    const Rec *a = pa, *b = pb;
    if (a->key != b->key) return (a->key > b->key) - (a->key < b->key);
    return (a->idx > b->idx) - (a->idx < b->idx);
}
```

```text
--- Example 9.21: making qsort stable with a tie-breaking key
qsort (key,idx): Gus:60 Ben:72 Eli:72 Hal:72 Ana:85 Cai:85 Fay:85 Dee:90
identical to the stable merge sort: yes
sizeof(Rec) = 16 bytes
```

With no ties, the sorted order is unique and every correct sort
produces it. `Rec` is two `int`s and a pointer, 16 bytes on LP64.

#### Exercises

**Exercise 9.26.** Which of the course's four sorts are stable? Give the
line of code that decides it in each case.

<details><summary>Answer</summary>

Bubble sort (swaps only if `arr[i] > arr[i + 1]`, strictly), insertion
sort (shifts only while `arr[j - 1] > key`, strictly) and merge sort
(`arr[i] <= arr[j]`) are stable. Selection sort is not: its long-range
`swap(&arr[i], &arr[min_index])` can jump an element over an equal one
(Exercise 9.13).

</details>

**Exercise 9.27.** Write a test that detects an unstable sort. What
input should it use, and what does it check?

<details><summary>Hint</summary>

Sort an array of `(key, index)` pairs whose keys are drawn from a small
range, so that there are many ties, with the index set to the original
position. After sorting, check that the keys are non-decreasing and that
within every run of equal keys the indices increase.

</details>

**Exercise 9.28.** A table of students must be ordered by grade, and by
name within each grade. Explain how to do this with two calls to a stable
sort, and in which order the calls must be made.

<details><summary>Answer</summary>

Sort by name first, then by grade. The stable second sort keeps each
grade's students in the order the first left them, by name: the *last*
sort sets the primary key. Radix sort uses the same idea, digit by
digit.

</details>

### 9.3.3 The Comparison Lower Bound

Merge sort uses about `n log₂ n` comparisons. Is a cleverer algorithm
possible? For any sort that learns about the data only by comparing
elements, the answer is: hardly.

#### Decision Trees

A *comparison sort* learns about its input only by asking "is
`a[i] < a[j]`?". On `n` elements it can be drawn as a binary *decision
tree*: each internal node is a comparison, its children are what happens
after each answer, and each leaf is a finished output. Different input
orders need different rearrangements and so reach different leaves: the
tree has at least `n!` leaves. A tree of height `h` has at most `2^h`,
so

    worst-case comparisons ≥ ⌈log₂ n!⌉.

This is the *information-theoretic lower bound*: each comparison yields
at most one bit, and identifying one permutation among `n!` needs
`log₂ n!` bits.

**Example 9.22** (a decision tree for n = 3). With three elements there
are `3! = 6` leaves, and `⌈log₂ 6⌉ = 3`. The program counts the
comparisons of insertion and merge sort on all six orders:

```text
--- Example 9.22: a decision tree for n = 3
input    insertion  merge
1 2 3          2      2
1 3 2          3      2
2 1 3          2      3
2 3 1          3      3
3 1 2          3      3
3 2 1          3      3
leaves 3! = 6, ceil(log2 6) = 3
worst: insertion 3, merge 3; total: insertion 16, merge 16
```

Both reach the bound of 3: two comparisons distinguish only four
outcomes. Both average `16/6 ≈ 2.67`, above `log₂ 6 ≈ 2.58`, a bound
that also holds for the average (Exercise 9.30).

#### Merge Sort Over All 40,320 Permutations

For `n = 8` the bound is `⌈log₂ 40320⌉ = 16`, since `2^15 = 32,768 <
40,320 ≤ 65,536 = 2^16`, and merge sort's worst case is
`8 × 3 − 8 + 1 = 17`. The instrumented copy confirms both by brute force
and checks that the course's `merge_sort` produces the same sorted array
on every input.

**Example 9.23** (merge sort on all 40320 permutations of 8).

```text
--- Example 9.23: merge sort on all 40320 permutations of 8
permutations 40320: worst 17, mean 15.733 comparisons
permutations that need the worst case: 10240
information bound ceil(log2 8!) = 16; n lg n - n + 1 = 17
course merge_sort agrees on every permutation: yes
```

Merge sort is one comparison above the bound in the worst case, and a
quarter of all inputs need that worst case. Its mean, 15.733, is below
16, as an average may be. An algorithm that achieves 16 exists: *merge
insertion*, published by Ford and Johnson (1959), which pairs up
elements, sorts the winners recursively, and inserts the losers by binary
search in a carefully chosen order. No algorithm can do better than 16,
by the decision-tree argument.

#### Stirling's Approximation

How large is `log₂ n!`? Stirling's formula
`ln n! = n ln n − n + ½ ln(2πn) + O(1/n)` gives, in base 2,

    log₂ n! ≈ n log₂ n − n log₂ e + ½ log₂(2πn),   log₂ e ≈ 1.443.

So every comparison sort needs at least about `n log₂ n − 1.443n`
comparisons, and merge sort's `n log₂ n − n + 1` for powers of two is
only `0.443n` above that.

**Example 9.24** (lower bound, merge sort and merge insertion,
n = 1..12). The table compares the exact bound, the leading terms of
Stirling, merge sort's worst case (checked by exhaustive enumeration for
`n ≤ 9`), and merge insertion's worst case,
`F(n) = Σ_{k=1}^{n} ⌈log₂(3k/4)⌉`:

```text
--- Example 9.24: lower bound, merge sort and merge insertion, n = 1..12
 n  ceil(lg n!)  n lg n - 1.443n  merge worst  merge-insertion
 1            0             -1.4            0                0
 2            1             -0.9            1                1
 3            3              0.4            3                3
 4            5              2.2            5                5
 5            7              4.4            8                7
 6           10              6.9           11               10
 7           13              9.6           14               13
 8           16             12.5           17               16
 9           19             15.5           21               19
10           22             18.8           25               22
11           26             22.2           29               26
12           29             25.7           33               30
```

Merge insertion meets the bound for every `n ≤ 11`, and merge sort falls
behind from `n = 5`. At `n = 12` merge insertion needs 30, one more than
the bound, and Knuth (1998) records that an exhaustive computer search
proved 30 to be the true minimum: the bound is not always attainable.
The middle column omits the `½ log₂(2πn)` term, so it lies a few units
below the exact bound. Merge insertion is a practical curiosity: its
bookkeeping costs more than the comparisons it saves.

#### Exercises

**Exercise 9.29.** Compute `⌈log₂ 4!⌉` and `⌈log₂ 5!⌉`. Can merge sort
sort five elements in the minimum possible number of comparisons?

<details><summary>Answer</summary>

`log₂ 24 ≈ 4.58`, so 5; `log₂ 120 ≈ 6.91`, so 7. Merge sort's worst
case for `n = 5` is `5 × 3 − 8 + 1 = 8`, one too many; merge insertion
achieves 7.

</details>

**Exercise 9.30.** The decision-tree argument bounds the worst case.
Explain why it also bounds the *average* number of comparisons over all
`n!` inputs.

<details><summary>Answer</summary>

The average is the mean depth of the `n!` leaves. Among binary trees with
`L` leaves the mean leaf depth is smallest when the tree is as balanced
as possible, and it is then at least `log₂ L`. (Equivalently, by Kraft's
inequality, `Σ 2^{−d_i} ≤ 1` forces `Σ d_i/L ≥ log₂ L`.) So the average is
at least `log₂ n!`, as the mean 15.733 ≥ 15.30 of Example 9.23 shows.

</details>

**Exercise 9.31.** Derive the constant 1.443 from Stirling's formula, and
evaluate the approximation including the `½ log₂(2πn)` term for `n = 8`.

<details><summary>Answer</summary>

Dividing `ln n! ≈ n ln n − n` by `ln 2` gives `n log₂ n − n/ln 2`, and
`1/ln 2 = log₂ e ≈ 1.4427`. For `n = 8`: `24 − 11.54 + ½ log₂(50.27)
≈ 24 − 11.54 + 2.83 = 15.28`, against the exact `log₂ 40320 = 15.30`.

</details>

## 9.4 qsort, Comparators and Choosing a Sort

The C library's `qsort` sorts arrays of any type and is what production
code should usually call. Using it correctly comes down to the
comparator and a contract that is easy to break.

### 9.4.1 qsort and the Comparator Contract

Everything `qsort` knows about order comes from the comparator, so a
wrong comparator gives a wrong sort, or worse.

#### Generic Sorting Through void Pointers

C11 §7.22.5.2 declares

```c
void qsort(void *base, size_t nmemb, size_t size,
           int (*compar)(const void *, const void *));
```

`qsort` sees `nmemb` blocks of `size` raw bytes, moves them with byte
copies like the course's `generic_swap`
([§12.4.1](12-advanced-topics.md#1241-type-erasure-with-void--and-memcpy)),
and asks `compar` to order two of them. The comparator converts each `const void *` back
to the element type:

```c
static int compare_ints_asc(const void *a, const void *b)
{
    int x = *(const int *)a;
    int y = *(const int *)b;
    return (x > y) - (x < y);           /* avoids overflow of x - y */
}

static int compare_ints_desc(const void *a, const void *b)
{
    return compare_ints_asc(b, a);      /* just flip the arguments */
}
```

Each relational operator yields the `int` 1 or 0 (C11 §6.5.8p6), so
`(x > y) - (x < y)` is 1, 0 or −1, cannot overflow, and compiles to
branch-free code. Flipping the arguments reverses the order. The
comparator must have exactly this type: calling a function of type
`int (const int *, const int *)` through a cast pointer is undefined
behaviour (§6.3.2.3p8), even when it appears to work.

**Example 9.25** (qsort both ways with the course comparators).

```text
--- Example 9.25: qsort both ways with the course comparators
qsort (asc)  : [1, 3, 7, 19, 27, 42, 65, 88]
qsort (desc) : [88, 65, 42, 27, 19, 7, 3, 1]
compare_ints_asc(5, 9) = -1, compare_ints_desc(5, 9) = 1
```

The most common `qsort` bug is a missing level of indirection: for an
array of `const char *`, the comparator receives pointers *to* those
pointers:

```c
static int cmp_strings(const void *a, const void *b)
{
    const char *const *x = a;
    const char *const *y = b;
    return strcmp(*x, *y);
}
```

**Example 9.26** (sorting strings and structs). The program sorts five
names, then four of the course's `Student` records ([Chapter 6](06-structs-enums-unions.md)) by grade
point average, highest first, printing them with `student_print`:

```text
--- Example 9.26: sorting strings and structs
names : bentley dijkstra floyd hoare knuth
Student { name: Chen     id: 1003, gpa: 3.95 }
Student { name: Alice    id: 1001, gpa: 3.80 }
Student { name: Dana     id: 1004, gpa: 3.50 }
Student { name: Bob      id: 1002, gpa: 3.10 }
sizeof(Student) = 48, qsort moves that many bytes per element
```

`Student` holds a 32-byte name, a 4-byte `int`, 4 bytes of padding and
an 8-byte-aligned `double`: 48 bytes on x86-64 Linux, by the layout rules
of [§6.2.2](06-structs-enums-unions.md#622-the-layout-rules), all moved
by every swap.

#### The Contract: A Strict Weak Ordering

The standard requires that the comparator's results "be consistent with
one another", which "for qsort ... shall define a total ordering on the
array" (C11 §7.22.5p4). Since equal elements are allowed, this means what
mathematicians call a *strict weak ordering*: writing `a ≺ b` for
`cmp(a, b) < 0`,

- *irreflexive and antisymmetric*: `cmp(a, b)` and `cmp(b, a)` have
  opposite signs, or are both zero;
- *transitive*: `a ≺ b` and `b ≺ c` imply `a ≺ c`;
- *transitive equivalence*: if `a` ties with `b` and `b` with `c`, then
  `a` ties with `c`.

The requirement is a "shall" outside a constraint, so breaking it is
undefined behaviour (C11 §4p2). Intuitively, a sort is a machine for
exploiting transitivity: once it knows `a ≺ b` and `b ≺ c` it never asks
about `a` and `c`. A comparator that lies about transitivity sends that
machine into states its author never considered.

**Example 9.27** (checking the comparator contract on extreme values).
The program tests both properties over every pair and triple drawn from
seven boundary values, `INT_MIN`, `INT_MIN + 1`, −1, 0, 1,
`INT_MAX − 1` and `INT_MAX`, for the course comparator and for
`return x - y;` (its overflowing cases are computed without undefined
behaviour, as in Example 9.5):

```text
--- Example 9.27: checking the comparator contract on extreme values
7 values, 49 ordered pairs, 343 triples
compare_ints_asc  : antisymmetry violations  0, transitivity violations  0
x - y (wrapping)  : antisymmetry violations  6, transitivity violations 51
```

#### Why x − y Is Wrong

`return x - y;` looks natural and is correct whenever the difference fits
in an `int`. When it does not, the subtraction overflows, which is
undefined behaviour (C11 §6.5p5). On x86-64 the `sub` instruction wraps
modulo 2³², and that is what an unoptimized build usually returns.

**Example 9.28** (why x − y is wrong).

```text
--- Example 9.28: why x - y is wrong
INT_MIN - 1 = -2147483649; reduced to 32 bits = 2147483647 (positive!)
compare_ints_asc(INT_MIN, 1) = -1
x - y says: INT_MIN < 0 (-2147483648), 0 < INT_MAX (-2147483647), INT_MAX < INT_MIN (-1)
```

The true difference `INT_MIN − 1` does not fit; wrapped, it becomes
`INT_MAX`, a positive result that claims `INT_MIN > 1`. Worse, the
wrapped comparator contains a cycle, `INT_MIN ≺ 0 ≺ INT_MAX ≺ INT_MIN`,
like a game of rock–paper–scissors: there is no correct sorted order of
those three values. A comparator that violates transitivity can make
some `qsort` implementations read or write out of bounds; in 2024 Qualys
reported exactly this memory corruption in glibc's `qsort`. The course's
`(x > y) - (x < y)` is correct for every pair.

**Example 9.29** (finding a bad comparator with random triples). Boundary
values are easy to forget, so a test should also try random triples
`x, y, z` from the full `int` range and check that `x ≺ y` and `y ≺ z`
imply `x ≺ z`. The program then runs a generic insertion sort with each
comparator on five values:

```text
--- Example 9.29: finding a bad comparator with random triples
100000 random triples: x - y fails 12619 times, compare_ints_asc 0 times
first failing triple: x = -257014107, y = 1797038552, z = 1999834401
insertion sort with x - y: 0 1 2147483647 -2147483648 -1
insertion sort with compare_ints_asc: -2147483648 -1 0 1 2147483647
```

About one random triple in eight exposes `x − y`, so a hundred random
tests find it with near certainty. The "sorted" output under `x − y`
puts `INT_MIN` after `INT_MAX`. A simple insertion sort only misorders;
an optimized `qsort` that skips bounds checks because it trusts
transitivity can do much worse.

#### Exercises

**Exercise 9.32.** Write an ascending comparator for `double`. What does
`(x > y) - (x < y)` return when `x` is a NaN, and why does that break
the contract?

<details><summary>Answer</summary>

`return (x > y) - (x < y);` works for ordinary values; for 1.5 and 2.5 it
gives −1. Every comparison with a NaN is false, so a NaN "ties" with every
value. Then `1 ~ NaN` and `NaN ~ 2` but `1 ≺ 2`: equivalence is not
transitive. Either remove NaNs before sorting or order them explicitly,
for example after all numbers.

</details>

**Exercise 9.33.** Find the bug: an array `const char *names[]` is
sorted with `qsort(names, n, sizeof names[0], (int (*)(const void *,
const void *))strcmp)`.

<details><summary>Answer</summary>

`qsort` passes pointers to the elements, that is `const char **`, but
`strcmp` treats them as `const char *` and compares the bytes of the
pointers themselves. The result is a meaningless order, and calling
`strcmp` through a function pointer of a different type is undefined
behaviour as well. Use `cmp_strings` above.

</details>

**Exercise 9.34.** What is wrong with the comparator
`return *(const int *)a > *(const int *)b;`?

<details><summary>Answer</summary>

It never returns a negative value, so `cmp(1, 2) == 0` (a tie) while
`cmp(2, 1) == 1`: the results are not antisymmetric. A sort that asks
only `cmp(a, b) > 0` may still work, but another implementation, or the
same one on another input, may not.

</details>

**Exercise 9.35.** Show that `return x - y;` is a correct comparator if
all values lie in `[0, INT_MAX]`.

<details><summary>Answer</summary>

The difference then lies in `[−INT_MAX, INT_MAX]`, from
−2,147,483,647 to 2,147,483,647, which fits in `int`. No overflow means
the sign of `x − y` is the true sign of the comparison. The argument
fails as soon as negative values are allowed, which is why the general
form is safer.

</details>

### 9.4.2 Choosing an Algorithm

No single sort is best for every input, so real libraries combine
them.

#### Hybrid Sorts

Merge sort recurses all the way down to single elements, so half of its
calls do nothing but return. Library sorts stop the recursion at a small
*cutoff* and finish each short range with insertion sort, whose low
overhead and sequential, predictable access suit small ranges. Musser's
introsort (1997), used by most C++ libraries, and Timsort, Python's sort,
both work this way.

**Example 9.30** (a hybrid merge sort with an insertion-sort cutoff). The
program sorts the same 1024 random values with cutoffs of 1 (plain merge
sort), 8, 16 and 32, counting range calls, comparisons and writes:

```text
--- Example 9.30: a hybrid merge sort with an insertion-sort cutoff
cutoff   range calls   comparisons   element writes
     1          2047          8945            10240
     8           255          9347             8914
    16           127         10719            10030
    32            63         13905            13057
```

The calls fall as `2n/c − 1`, from 2047 to 63, while the comparisons
rise, because insertion sort is quadratic within each range. The best
cutoff balances call overhead against extra comparisons on the actual
hardware; typical libraries use 16 to 64. That choice can only be made
by timing, which is why this example counts and does not time.

#### Putting It Together

**Example 9.31** (every course sort against qsort on 2000 values with
duplicates). As a final property test, each course sort runs on 2000
values drawn from only 50 distinct values, and its output is compared
with `qsort`'s:

```text
--- Example 9.31: every course sort against qsort on 2000 values with duplicates
bubble_sort     matches qsort
selection_sort  matches qsort
insertion_sort  matches qsort
merge_sort      matches qsort
4 of 4 agree; distinct values 50, min -25, max 24
```

The chapter's measurements condense into one table:

| Algorithm | Comparisons | Writes | Extra memory | Stable | Best for |
|---|---|---|---|---|---|
| bubble | `Θ(n²)`, `n − 1` if sorted | `I` swaps | none | yes | teaching |
| selection | `n(n − 1)/2` always | `≤ n − 1` swaps | none | no | expensive writes |
| insertion | `I + n − 1` at most | `I` shifts | none | yes | small or nearly sorted |
| merge | `≤ n⌈lg n⌉ − 2^{⌈lg n⌉} + 1` | `n` per level | `n` elements | yes | guaranteed `n log n`, stability |
| `qsort` | unspecified, typically `n log n` | unspecified | unspecified | not guaranteed | general use |

#### Exercises

**Exercise 9.36.** How many range calls does the hybrid make for
`n = 1024` with a cutoff of 64?

<details><summary>Answer</summary>

The leaves are `1024/64 = 16` ranges, so there are `2 × 16 − 1 = 31`
calls, `2n/c − 1`.

</details>

**Exercise 9.37.** Example 9.30 shows that the hybrid makes *more*
comparisons than plain merge sort. Why can it still be faster?

<details><summary>Answer</summary>

Every call costs a stack frame and every merge copies its range twice.
Insertion sort on 16 adjacent `int`s stays within one or two cache
lines, with no calls, so its extra comparisons are cheap.

</details>

**Exercise 9.38.** Choose an algorithm and justify it: (a) re-sorting a
list of 10⁶ timestamps after appending 20 late records; (b) sorting 10⁷
records by key so that equal keys keep their order; (c) sorting 1000
records of 4 kB each stored in flash memory.

<details><summary>Answer</summary>

(a) Insertion sort, at `Θ(n + I)`, if the records are only slightly
late; otherwise sort the 20 new records and merge them into the rest in
one linear pass. (b) Merge sort, or `qsort` with an index tie-break
as in Example 9.21. (c) Sort an array of indices with any good sort and
move each record at most once; failing that, selection sort's `n − 1`
swaps.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages —
  C*, International Organization for Standardization, 2011.
- D. E. Knuth, *The Art of Computer Programming, Volume 3: Sorting and
  Searching*, 2nd ed., Addison-Wesley, 1998.
- T. H. Cormen, C. E. Leiserson, R. L. Rivest and C. Stein,
  *Introduction to Algorithms*, 3rd ed., MIT Press, 2009.
- R. Sedgewick and K. Wayne, *Algorithms*, 4th ed., Addison-Wesley, 2011.
- J. Bentley, *Programming Pearls*, 2nd ed., Addison-Wesley, 2000.
- L. R. Ford and S. M. Johnson, *A Tournament Problem*, The American
  Mathematical Monthly, 1959.
- D. R. Musser, *Introspective Sorting and Selection Algorithms*,
  Software: Practice and Experience, 1997.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat,
  2007.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
