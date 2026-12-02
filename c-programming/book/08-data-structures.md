# Chapter 8 — Data Structures

A *data structure* is a way of arranging values in memory so that the
operations a program needs are cheap. Python hands you `list`, `dict` and
`collections.deque` ready-made; C hands you arrays, structs, pointers and
`malloc`, and expects you to build the rest. A structure you have built
yourself holds no secrets: you know what each element costs, which
operations jump around in memory, and who frees what. This chapter
builds, tests and measures the five structures of the course's Chapter 8
code: the singly linked list, the array-backed stack, the circular
queue, the binary search tree and the chained hash table.

The chapter has two threads. The first is the classical one: invariants,
pointer manipulation and asymptotic cost, written as `O(n)`. The second is
what the hardware does with those structures, and here the textbook story
needs correcting. Memory moves in 64-byte *cache lines*, and a load that
misses every cache costs around a hundred nanoseconds, the time for several
hundred instructions. Summing four million integers stored in an array and
summing the same integers stored in a linked list whose nodes are scattered
through memory are both `O(n)`. In the course's measurement the list is 76
times slower. The second thread explains that factor and shows how real
systems avoid paying it.

Along the way come ideas worth carrying into any C program: the
pointer-to-pointer cursor, status returned separately from data, unsigned
counters that wrap on purpose, a hash function whose weakness is one line of
modular arithmetic, and a macro that made a linear tree traversal
exponential. After the chapter you can implement each structure safely, predict its cost in operations *and* in cache lines, and
recognize when a different layout would be faster.

The chapter rests on [Chapter 6](06-structs-enums-unions.md) (struct layout
and padding) and [Chapter 7](07-dynamic-memory.md) (`malloc`, `free`, the
ownership rule and glibc's chunk sizes), with the unsigned arithmetic of
[Chapter 1](01-fundamentals.md) and the recursion of [Chapter 2](02-functions.md) used
along the way. The sorting and searching of [Chapter 9](09-algorithms.md) work on the arrays this chapter recommends,
and the macro pitfall met in [§8.4](08-data-structures.md#84-trees-and-hash-tables) is treated in full in
[Chapter 12](12-advanced-topics.md).

## 8.1 Linked Lists

An array keeps its elements side by side; a *linked list* keeps each element
in its own small object, a *node*, which points to the next. Its shape lives
in pointers, which makes it the natural place to practise the skills of
[Chapter 5](05-pointers.md).

### 8.1.1 Nodes, Heads and the Empty List

A list needs one type, the node, and one variable, a pointer to the first
node.

#### Self-Referential Structures

The course declares its node as

```c
typedef struct ListNode {
    int value;
    struct ListNode *next;
} ListNode;
```

The member `next` points to another object of the same type. A structure
may not contain a member of *incomplete* type, one whose size is not yet
known (C11 §6.7.2.1p3), and `struct ListNode` is incomplete until its
closing brace (C11 §6.7.2.3p4): a struct containing itself would have
infinite size. A pointer, though, has the same size whatever it points to,
so a member of type `struct ListNode *` is allowed.

Notice the two names. The *tag* `struct ListNode` (C11 §6.7.2.3) is in
scope from the first line; the typedef name `ListNode` only after the final
semicolon, so inside the braces `ListNode *next;` would not compile.

Think of a treasure hunt: each clue (a node) carries a piece of the prize
(`value`) and the location of the next clue (`next`). The clues can be
anywhere in the house, and the last one says "the end", in C `NULL`.

**Example 8.1** (The ListNode layout). What does one node cost? An `int` is
4 bytes and a pointer 8, but the pointer must sit at an address that is a
multiple of 8, its *alignment*. The compiler therefore inserts 4 bytes of
padding after `value`, exactly as for the structs of
[§6.2.1](06-structs-enums-unions.md#621-alignment):

```text
--- Example 8.1: The ListNode layout
sizeof(int) = 4, sizeof(ListNode *) = 8
offsetof(ListNode, value) = 0, offsetof(ListNode, next) = 8
sizeof(ListNode) = 16 (4 bytes of padding)
```

`offsetof` (C11 §7.19p3) gives the byte position of a member. The first
member is always at offset 0, because C11 §6.7.2.1p15 forbids padding at
the start of a struct. The other numbers are properties of the book's
platform (x86-64 Linux, LP64): on a 32-bit system a pointer is 4 bytes and
the node shrinks to 8. Half of every node is the link, a quarter
padding.

#### The List Is Its Head Pointer

The course has no `List` struct. A list is simply a variable of type
`ListNode *` that points to the first node, the *head*, and the empty list
is `NULL`: no list object, no length field, nothing to initialize but one
pointer.

```c
ListNode *list = NULL;          /* the empty list */
list_push_back(&list, 10);
list_push_back(&list, 20);
list_push_back(&list, 30);
list_push_front(&list, 5);
```

Every traversal follows the same loop: start at the head and step along
`next` until `NULL`. The course's `list_length` and `list_find` are the
shortest possible examples:

```c
static size_t list_length(const ListNode *head)
{
    size_t n = 0;
    for (; head != NULL; head = head->next) n++;
    return n;
}
```

`head` is the function's own copy of the caller's pointer, so moving it
changes nothing outside, and the `const` promises the nodes are only read.
Compared with Python's `for x in xs:`, in C you hold the cursor yourself.

**Example 8.2** (Building the course list). The four calls above produce a
list of length 4. `list_find` returns a pointer to the first node holding
the value, or `NULL`, so the caller can both test for presence and modify the
node it found:

```text
--- Example 8.2: Building the course list
list    : 5 -> 10 -> 20 -> 30 -> NULL  (length 4)
find 20 : found
find 99 : not found
```

The program checks that `list_find(list, 20)` is the third node itself,
`list->next->next`. Returning `NULL` for "not found" works because a valid
node pointer is never `NULL`; the stack of [§8.2](08-data-structures.md#82-stacks-and-queues) needs another
convention, since every `int` is a possible value.

#### Changing the Caller's Head: ListNode **

`list_push_front` must make a new node the head, which means changing the
caller's variable `list`. But C passes every argument by value (C11
§6.5.2.2p4): the function receives a copy. Changing a copy of a pointer
changes nothing for the caller. The fix is the same as for `swap` in
[§5.1.2](05-pointers.md#512-pass-by-value-and-the-swap-function): pass the *address* of the variable to change. The variable is a
`ListNode *`, so its address is a `ListNode **`:

```c
static bool list_push_front(ListNode **head, int value)
{
    ListNode *node = malloc(sizeof *node);
    if (node == NULL) return false;
    node->value = value;
    node->next = *head;
    *head = node;
    return true;
}
```

Read `*head` as "the caller's head pointer": the new node's `next` takes
its old value, then it is overwritten with the new node. Swapping the two
lines makes the node point to itself. An analogy: a friend given a
photocopy of your address book can scribble on it without changing your
page; to change your entry, they need to know where the original is.

**Example 8.3** (Why the head is passed as ListNode **). The program
contrasts two helpers that try to make `node` the head:

```c
static void set_head_by_value(ListNode *head, ListNode *node)
{
    head = node;      /* changes the local copy only */
    (void)head;       /* silences "set but not used" */
}
static void set_head_by_pointer(ListNode **head, ListNode *node)
{
    *head = node;     /* changes the caller's variable */
}
```

```text
--- Example 8.3: Why the head is passed as ListNode **
after set_head_by_value(head, node)   : head is NULL
after set_head_by_pointer(&head, node): head is the node, 7 -> NULL
```

A `push_front` written by value allocates a node, links it into a list only
the function can see, and returns: the node is unreachable, a *memory leak*,
which LeakSanitizer reports at exit with the call stack of the `malloc`. The
alternative design returns the new head, `head = push_front(head, v)`, the
style of the course's tree ([§8.4](08-data-structures.md#84-trees-and-hash-tables)); the `**` style cannot be misused
by forgetting the assignment.

#### Exercises

**Exercise 8.1.** Predict `sizeof` for `struct DNode { double v; struct
DNode *next; }` and for `struct CNode { char c; struct CNode *next; }` on
the book's platform. How much of each is padding?

<details><summary>Answer</summary>

Both are 16 bytes. `DNode` has no padding: 8 + 8. `CNode` has 1 byte of
data, 7 of padding to align `next`, then 8 bytes of pointer. A `char` list
uses 1/16 of its memory for data.

</details>

**Exercise 8.2.** Why does the following fail to compile, and what are two
ways to fix it?

```c
typedef struct { int value; Node *next; } Node;
```

<details><summary>Answer</summary>

`Node` is not declared until the end of the typedef, so `Node *next` names
an unknown type. Fix 1: give the struct a tag and use it inside,
`typedef struct Node { int value; struct Node *next; } Node;`. Fix 2:
declare the typedef first, `typedef struct Node Node;`, then define
`struct Node { int value; Node *next; };`. The second form also lets
headers expose `Node *` while hiding the members (an *opaque type*).

</details>

**Exercise 8.3.** Starting from an empty list, what does
`list_push_front` called with 1, then 2, then 3 produce? What does
`list_push_back` with the same values produce?

<details><summary>Answer</summary>

`3 -> 2 -> 1 -> NULL` for push-front, since each new value goes before the
others; `1 -> 2 -> 3 -> NULL` for push-back. Push-front builds a list in
reverse order, which is why many C programs build with push-front and then
call `list_reverse` once.

</details>

### 8.1.2 Deleting, Reversing and Freeing

Deletion and reversal rewire existing pointers, and freeing must destroy
nodes without touching what it destroyed. Each has a classic bug and a
clean idiom.

#### The Pointer-to-Pointer Cursor

To delete a node you must change the pointer that points *to* it. For the
first node that pointer is the caller's head; for any other node it is the
`next` field of the predecessor. Textbook code handles the two cases
separately, with a `prev` variable and a branch. The course's
`list_delete` avoids both by walking a cursor of type
`ListNode **` that always holds *the address of the pointer to the current
node*:

```c
static bool list_delete(ListNode **head, int value)
{
    for (ListNode **cur = head; *cur != NULL; cur = &(*cur)->next) {
        if ((*cur)->value == value) {
            ListNode *doomed = *cur;
            *cur = doomed->next;
            free(doomed);
            return true;
        }
    }
    return false;
}
```

At the start `cur` is `head`, the address of the caller's variable. After
one step it is `&first->next`, the address of a field inside the first node.
Either way `*cur = doomed->next` overwrites exactly the pointer that leads
to the doomed node, so head removal and middle removal are the same line.

Picture a row of people each pointing at the next: to remove someone you
must reach the *finger* pointing at them. The cursor walks from finger to
finger.

**Example 8.4** (Deleting with a pointer-to-pointer cursor). Deleting from
`1..5` at the head, in the middle, at the tail, and a value that is absent:

```text
--- Example 8.4: Deleting with a pointer-to-pointer cursor
start      : 1 -> 2 -> 3 -> 4 -> 5 -> NULL
delete 1 (head   ) -> true  : 2 -> 3 -> 4 -> 5 -> NULL
delete 3 (middle ) -> true  : 2 -> 4 -> 5 -> NULL
delete 5 (tail   ) -> true  : 2 -> 4 -> NULL
delete 9 (missing) -> false : 2 -> 4 -> NULL
```

These four cases, plus the empty list, are the test plan for any deletion
routine. Inside the `if` the node is unlinked first and freed second;
the other order would read `doomed->next` from freed memory.

#### In-Place Reversal

`list_reverse` turns `1 -> 2 -> 3` into `3 -> 2 -> 1` without allocating
anything, by pointing every `next` at the predecessor instead of the
successor:

```c
static void list_reverse(ListNode **head)
{
    ListNode *prev = NULL;
    ListNode *cur = *head;
    while (cur != NULL) {
        ListNode *next = cur->next;
        cur->next = prev;
        prev = cur;
        cur = next;
    }
    *head = prev;
}
```

Three pointers roll along the list. `next` must be saved before
`cur->next` is overwritten, because that field is the only route to the
rest of the list; overwrite it first and the remainder is lost (and
leaked). The *loop invariant*, as for Euclid's algorithm in
[§2.4.1](02-functions.md#241-euclids-algorithm), is: `prev` heads
the already-reversed part, `cur` heads the untouched part, and together they
hold every node once. At the start the reversed part is empty; at the end
the untouched part is, so `prev` is the answer.

In railway terms: uncouple the front carriage of the old train and couple
it to the front of a new train on a second track, until the first track is
empty.

**Example 8.5** (Reversing in place). The reversal of `1..5`, a second
reversal that must restore the original, and the edge cases:

```text
--- Example 8.5: Reversing in place
reverse(1..5)          : 5 -> 4 -> 3 -> 2 -> 1 -> NULL
reverse(reverse(1..5)) : 1 -> 2 -> 3 -> 4 -> 5 -> NULL
reverse(empty) : NULL   reverse(1) : 1 -> NULL
```

`reverse(reverse(L)) == L` is a *property test*: it holds for every list,
so it can be checked on random inputs without knowing the answer.

#### Freeing Without Touching Freed Memory

A list of `n` nodes came from `n` calls to `malloc`, so it needs `n` calls
to `free`. The tempting loop is

```c
for (ListNode *p = head; p != NULL; p = p->next)   /* WRONG */
    free(p);
```

After `free(p)` the node no longer exists; its lifetime has ended, and the
value of every pointer to it becomes *indeterminate* (C11 §6.2.4p2). The
step `p = p->next` then reads a member of a dead object, which is undefined
behaviour. On the book's platform it typically reads garbage at once,
because glibc's tcache
([§7.3.1](07-dynamic-memory.md#731-glibcs-chunks-bins-and-arenas)) stores its own bookkeeping in the first
16 bytes of a freed small chunk, exactly where `value` and `next` were; with
another allocator the same loop may appear to work for years. Under
AddressSanitizer it stops at once with a *heap-use-after-free* report naming
the read, the `free` and the original `malloc`.

The course saves the successor first:

```c
static void list_free(ListNode **head)
{
    ListNode *cur = *head;
    while (cur != NULL) {
        ListNode *next = cur->next;
        free(cur);
        cur = next;
    }
    *head = NULL;
}
```

Setting the caller's head to `NULL` leaves an empty list instead of a
*dangling pointer*, one that still holds the address of freed memory.

**Example 8.6** (Freeing a long list). A thousand nodes built with
`list_push_back`, freed with `list_free`:

```text
--- Example 8.6: Freeing a long list
built 1000 nodes; after list_free: head NULL, length 0
```

The evidence that all thousand were freed is the silence at exit:
LeakSanitizer fails the build on any block still allocated and unreachable.

#### Exercises

**Exercise 8.4.** Write `list_delete_all(ListNode **head, int value)`
that removes *every* node holding `value` and returns how many it removed,
using the pointer-to-pointer cursor. Where must the cursor *not* advance?

<details><summary>Answer</summary>

```c
size_t removed = 0;
ListNode **cur = head;
while (*cur != NULL) {
    if ((*cur)->value == value) {
        ListNode *doomed = *cur;
        *cur = doomed->next;
        free(doomed);
        removed++;
    } else {
        cur = &(*cur)->next;
    }
}
return removed;
```

After a removal `*cur` already holds the next candidate, so the cursor must
stay where it is; advancing would skip a node.

</details>

**Exercise 8.5.** Find the bug:

```c
void list_reverse_bad(ListNode **head) {
    ListNode *prev = NULL, *cur = *head;
    while (cur != NULL) {
        cur->next = prev;
        prev = cur;
        cur = cur->next;
    }
    *head = prev;
}
```

<details><summary>Answer</summary>

`cur->next` is overwritten before it is saved, so `cur = cur->next` reads
the value just stored, the old `prev`, which is `NULL` on the first pass.
The loop stops after one node, `*head` becomes the first node with
`next == NULL`, and every other node is leaked.

</details>

**Exercise 8.6.** A function receives `ListNode *head` and calls
`list_free(&head)`. Is the caller's list freed? Is the caller's pointer set
to `NULL`?

<details><summary>Answer</summary>

The nodes are freed, because the copy points to the same nodes. Only the
function's copy becomes `NULL`; the caller's variable still holds the old
address and is now dangling. To clear it the function itself must take a
`ListNode **`.

</details>

### 8.1.3 What a List Costs

Asymptotic cost first, then bytes, both against the growable array of
[Chapter 7](07-dynamic-memory.md), `IntVector`.

#### Operations Side by Side

A list operation costs the number of nodes it walks over:

| Operation | Course list | Array (`IntVector`) |
|---|---|---|
| read element `k` | `O(k)`: walk `k` links | `O(1)`: one address computation |
| insert at front | `O(1)` | `O(n)`: shift every element |
| insert at back | `O(n)` walk (course), `O(1)` with a tail pointer | `O(1)` amortized |
| delete a known node | `O(1)` given the link that points to it (the predecessor's `next`); `O(n)` from the node pointer alone | `O(n)`: shift the rest |
| find a value | `O(n)` | `O(n)`, or `O(log n)` if sorted |
| extra memory per element | one pointer + padding + `malloc` overhead | none, plus up to 2× spare capacity |

The list wins only where it does not move data: splicing a node in or out
when you already hold the right pointer. Everything that needs *position*
favours the array. The course's `list_push_back` walks to the last node on
every call; inserting the `k`-th value (`k ≥ 2`) walks `k − 2` links, so

    steps(n) = Σ_{k=2}^{n} (k − 2) = (n − 1)(n − 2)/2.

**Example 8.7** (Counting the steps of push_back). A copy of the course's
function with a step counter, against a list that also stores a pointer to
its last node:

```c
typedef struct {
    ListNode *head;
    ListNode *tail;
} TailList;
```

```text
--- Example 8.7: Counting the steps of push_back
n =   10: list_push_back walks     36 steps ((n-1)(n-2)/2 =     36); with a tail pointer 0
n =  100: list_push_back walks   4851 steps ((n-1)(n-2)/2 =   4851); with a tail pointer 0
n = 1000: list_push_back walks 498501 steps ((n-1)(n-2)/2 = 498501); with a tail pointer 0
```

Ten times more elements, a hundred times more steps: building with
`list_push_back` is *quadratic*, the trap of `strlen` in a loop condition in
[§3.3.3](03-arrays-strings.md#333-the-cost-of-not-knowing-the-length). One extra pointer removes it; a structure's cost depends on what
it remembers.

#### Memory per Element

Each node is a separate `malloc`, and
[§7.3.1](07-dynamic-memory.md#731-glibcs-chunks-bins-and-arenas) measured
what glibc reserves: an 8-byte size header before the payload, the total rounded up to
a multiple of 16, never less than 32 bytes. For a request of `n` bytes,

    chunk(n) = max(32, ⌈(n + 8)/16⌉ · 16).

**Example 8.8** (What one element costs in memory). The formula reproduces
[Chapter 7](07-dynamic-memory.md)'s measured chunk sizes; applied to a node it prices one `int`:

```text
--- Example 8.8: What one element costs in memory
malloc(n) chunk on 64-bit glibc: 1->32 16->32 24->32 25->48 100->112 1000->1008
bytes per int: array 4, ListNode 16, ListNode from its own malloc 32 (8x the array)
```

Eight times an array: 4 bytes of data, 4 of padding, 8 of pointer, 8 of
header and 8 of rounding. Other allocators round differently, and
AddressSanitizer replaces the allocator altogether, so the program computes
the figure instead of measuring it; but a list of small values is mostly
overhead under any allocator. Python pays a similar price: a `list` of
integers is an array of pointers to separate integer objects of 28 bytes or
more, one reason numerical code moves to NumPy arrays of raw numbers.

#### Exercises

**Exercise 8.7.** How many link steps does the course's `list_push_back`
take to build a list of 10⁵ values? At one nanosecond per step, how long is
that?

<details><summary>Answer</summary>

`(n − 1)(n − 2)/2 = 99999 · 99998 / 2 = 4,999,850,001` steps, about 5
seconds, and more in reality since long walks miss the cache ([§8.3](08-data-structures.md#83-caches-why-layout-beats-big-o)).
With a tail pointer: well under a millisecond.

</details>

**Exercise 8.8.** A doubly linked node holds an `int` and two pointers.
What are its `sizeof` and its glibc chunk size? What does it buy over the
singly linked node?

<details><summary>Answer</summary>

`sizeof` is 24 (4 + 4 padding + 8 + 8) and the chunk is
`max(32, ⌈32/16⌉·16) = 32`, the same as the singly linked node, so on glibc
the second pointer is free in memory terms. It buys `O(1)` deletion given
only a pointer to the node itself (no need for the predecessor) and
backward traversal.

</details>

**Exercise 8.9.** Add a `size_t length` field to `TailList` and keep it
correct in push-front, push-back and delete. Which list operation becomes
`O(1)` that was `O(n)`, and what bug becomes possible?

<details><summary>Answer</summary>

`list_length` becomes `O(1)`. The new bug is inconsistency: any function
that links or unlinks nodes without updating `length`, or `tail` when the
last node is deleted, silently breaks the invariant.

</details>

## 8.2 Stacks and Queues

A stack and a queue are defined by *which* element leaves next: the newest
(last in, first out, *LIFO*) or the oldest (first in, first out, *FIFO*).
The course backs both with a fixed array inside a struct: no pointers
between elements, no `malloc`, every operation `O(1)`. The queue introduces
the *ring buffer*, found in network cards, audio drivers and digital
filters; the last two sections follow it into production code.

### 8.2.1 The Array-Backed Stack

The course's stack also shows how C reports failure without exceptions.

#### LIFO and the Top Index

```c
#define STACK_CAPACITY 16

typedef struct {
    int items[STACK_CAPACITY];
    size_t top;
} Stack;
```

`top` is the index of the next free slot: `top == 0` means empty,
`top == STACK_CAPACITY` full. Push and pop are mirror images:

```c
s->items[s->top++] = value;     /* push: write, then move up   */
*out = s->items[--s->top];      /* pop:  move down, then read  */
```

Push uses the old value of `top`, pop the new one. Mixing conventions
(`items[++top]`) skips slot 0 and writes past the end when full. The image
is a pile of plates in a cafeteria: plates go on and come off the top. The
*call stack* of [§2.2.2](02-functions.md#222-the-call-stack) works the
same way.

**Example 8.9** (The course stack). The course's `demo_stack` pushes
11, 22, 33 and 44, peeks, and pops until empty:

```text
--- Example 8.9: The course stack
push 11  push 22  push 33  push 44
peek -> 44 (stays on the stack)
pops in LIFO order: 44 33 22 11
```

The values come out in reverse order, and after the peek `top` is still
4.

#### Failure as a Return Value

Pop must report whether it succeeded and, if so, the value. Python would
raise `IndexError`; C has no exceptions, and a *sentinel* such as `-1`
cannot work, because `-1` is a legitimate value. The course's idiom: the
return value carries the status, an *out-parameter* the data.

```c
static bool stack_pop(Stack *s, int *out)
{
    if (stack_is_empty(s)) return false;
    *out = s->items[--s->top];
    return true;
}
```

On failure `*out` is untouched, and `stack_push` refuses when full.
Writing `items[16]` in a 16-element array is undefined behaviour, and in
this struct the bytes just past `items` are `top` itself: an unchecked push
would overwrite the stack's own bookkeeping.

**Example 8.10** (Overflow and underflow as return values). Seventeen
pushes into a 16-slot stack, then pops until empty and one more:

```text
--- Example 8.10: Overflow and underflow as return values
pushes accepted: 16 of 17 (capacity 16); push 17 returned false
top was 16; after emptying: pop false, peek false, out-parameter untouched (-12345)
```

The caller decides what failure means. Ignoring the result is a bug that
GCC can flag with `__attribute__((warn_unused_result))`, or C23 with
`[[nodiscard]]`.

#### A Stack at Work: Matching Brackets

A stack fits whenever the most recent unfinished thing must be finished
first. Each closing bracket must match the most recent unmatched opener:
push every opener; on a closer, pop and compare; at the end the stack must
be empty.

**Example 8.11** (Matching brackets with a stack). The program's
`check_brackets` uses the course `Stack` and returns the index of the first
offending character, or the string's length when an opener is never
closed, with a reason:

```text
--- Example 8.11: Matching brackets with a stack
(a[i] + b) * {c - d}   balanced
([)]                   wrong closer at index 2
((x)                   opener never closed at index 4
x)                     closer with no opener at index 1
(empty)                balanced
```

Each failure has its own branch: a pop that fails, a pop that returns the
wrong opener, and a non-empty stack at the end. A compiler's parser does the
same for C's own brackets.

#### Exercises

**Exercise 8.10.** Rewrite `Stack` so it grows: store `int *items` and a
`capacity`, and double with `realloc` when full, as `vec_push` does in
[Chapter 7](07-dynamic-memory.md). What must `stack_free` do, and what happens to a pointer
obtained earlier from `&s->items[0]` after a push?

<details><summary>Answer</summary>

`stack_free` frees `items` and resets the fields. A pointer into the old
buffer becomes dangling whenever `realloc` moves the block, so it must not
be kept across a push; hold indices, not pointers, into a growable array.

</details>

**Exercise 8.11.** Predict the output of pushing 1, 2, 3, popping once,
pushing 4 and 5, then popping until empty.

<details><summary>Answer</summary>

The pop after 1, 2, 3 removes 3. The stack then holds 1, 2, 4, 5 (bottom to
top), so the pops give `5 4 2 1`.

</details>

### 8.2.2 The Circular Queue

A queue adds at the back and removes from the front. With a plain array,
removing from the front shifts every element, an `O(n)` operation; the
course lets the front move instead.

#### Head, Size and the Modulo Wrap

```c
#define QUEUE_CAPACITY 8

typedef struct {
    int items[QUEUE_CAPACITY];
    size_t head;
    size_t size;
} Queue;
```

`head` is the index of the oldest element. The next free slot is
`(head + size) % QUEUE_CAPACITY`, and dequeue advances `head` modulo the
capacity, so the array behaves as if its ends were glued together, a
*ring*:

```c
q->items[(q->head + q->size) % QUEUE_CAPACITY] = value;   /* enqueue */
*out = q->items[q->head];                                 /* dequeue */
q->head = (q->head + 1) % QUEUE_CAPACITY;
```

Think of a revolving sushi bar: dishes go on the empty plates behind the
occupied ones, diners take the oldest, and the belt is never rearranged.

**Example 8.12** (The course queue and its wrapped slots). First the course
demo, then a trace that forces the wrap. A dot marks a slot not currently
in the queue:

```text
--- Example 8.12: The course queue and its wrapped slots
enqueue 100  enqueue 200  enqueue 300  enqueue 400
dequeues in FIFO order: 100 200 300 400
enqueue 1..6   : slots [1 2 3 4 5 6 . .]  head 0  size 6
dequeue 4      : slots [. . . . 5 6 . .]  head 4  size 2
enqueue 7..11  : slots [9 10 11 . 5 6 7 8]  head 4  size 7
dequeue order  : 5 6 7 8 9 10 11
```

After the wrap, 9, 10 and 11 sit at indices 0–2, physically *before* the
older elements, yet leave in arrival order: the logical order lives in
`head`. The course demo, four items in eight slots, never wraps, and a test
that never wraps does not test a ring buffer.

#### Why Not Head and Tail?

The obvious alternative stores `head` and `tail`, the next free slot. But
then `head == tail` means *either* empty *or* full.

**Example 8.13** (Why the queue stores size, not tail). An empty and a full
queue, both with `head = 3`:

```text
--- Example 8.13: Why the queue stores size, not tail
empty queue: head 3 size 0 -> tail 3
full queue : head 3 size 8 -> tail 3
```

Designs with `head` and `tail` must waste a slot (call `CAP − 1` elements
full) or keep a flag. `head` + `size` makes both tests one comparison;
[§8.2.3](08-data-structures.md#823-production-rings-masks-and-free-running-counters) gives a third answer.

#### Thousands of Wraparounds

A ring's bugs hide at the wrap, so the test drives it with random bursts,
up to 8 enqueues and then up to 8 dequeues, for a thousand rounds, checking
that values leave in the order they entered.

**Example 8.14** (Thousands of wraparounds). The random numbers come from a
seeded *xorshift64\** generator, so the run is reproducible:

```text
--- Example 8.14: Thousands of wraparounds
course Queue: 3815 items through an 8-slot ring, head now 7, 476 full laps
```

All 3815 items left in order, and `head = 3815 mod 8 = 7`, since
`3815 = 476 · 8 + 7`. Comparing a structure with a trivially correct
*reference model*, here two counters `next_in` and `next_out`, is
*model-based* testing.

#### Exercises

**Exercise 8.12.** Starting from an empty course `Queue`, enqueue 0..7,
dequeue five times, enqueue 8..11. Give `head`, `size` and the slot the next
enqueue would use.

<details><summary>Answer</summary>

After eight enqueues `head = 0`, `size = 8`. Five dequeues give
`head = 5`, `size = 3`. Four enqueues use slots 0, 1, 2, 3, so `size = 7`
and the next free slot is `(5 + 7) % 8 = 4`.

</details>

**Exercise 8.13.** A student writes `queue_dequeue` as `*out =
q->items[q->head++]; q->size--;` without the modulo. After how many
dequeues does it misbehave, and how?

<details><summary>Answer</summary>

After eight dequeues `head` is 8, and the ninth reads `items[8]`, past the
end of the array: undefined behaviour, reading the bytes of `head` itself.
AddressSanitizer misses it, because those bytes are inside the struct, but
UBSan's array-bounds check (part of `-fsanitize=undefined`) reports it.

</details>

**Exercise 8.14.** Write `queue_peek(const Queue *q, int *out)` and
`queue_at(const Queue *q, size_t i, int *out)` returning the `i`-th oldest
element.

<details><summary>Answer</summary>

`queue_peek`: if empty return `false`, else `*out = q->items[q->head]`.
`queue_at`: if `i >= q->size` return `false`, else
`*out = q->items[(q->head + i) % QUEUE_CAPACITY]`.

</details>

### 8.2.3 Production Rings: Masks and Free-Running Counters

Production rings change two details of the course queue, for speed and
for concurrency, both resting on the unsigned arithmetic of
[§1.3.3](01-fundamentals.md#133-overflow).

#### Masking Instead of Dividing

With a variable divisor `%` compiles to a division, and a 64-bit `div`
costs tens of cycles against one for an addition. (A constant divisor, as
in the course, is turned into multiplications and shifts.) If the capacity
is a power of two, `2ᵏ`, then for unsigned `i`

    i % 2ᵏ == i & (2ᵏ − 1),

because the remainder is the low `k` bits: `i & 7` keeps the bits worth 4,
2 and 1 and drops everything worth 8 or more.

**Example 8.15** (Masking instead of dividing). The identity checked for
every `i` below 2²⁰, then a non-power-of-two and a negative operand:

```text
--- Example 8.15: Masking instead of dividing
i % 8 == (i & 7) for all i < 2^20: yes
i % 10 == (i & 9) for all i < 2^20: no (first failure at i = 2)
-1 % 8 = -1, (unsigned)-1 % 8 = 7, (unsigned)-1 & 7 = 7
```

The last line is why ring indices are unsigned. `/` truncates toward zero
and `(a/b)*b + a%b == a` (C11 §6.5.5p6), so `-1 % 8` is `-1`, not an
index. Converted to `unsigned`, `-1` becomes `UINT_MAX` (C11 §6.3.1.3p2),
whose remainder is 7 by either method.

#### Free-Running Counters

The second trick keeps `head` and `tail` as `uint32_t` counters that only
increase, the numbers of items ever removed and added, reduced to a slot
only when indexing, `buf[tail & (CAP − 1)]`. Then

    size = tail − head,

and this stays correct *even after the counters wrap past 2³²*, because
unsigned arithmetic is exact modulo 2³² (C11 §6.2.5p9): a true difference
below 2³² survives the wrap. Empty is `tail − head == 0`, full is
`tail − head == CAP`. Picture two odometers that roll over at 99999: if
they read 99998 and 00003, the distance is `3 − 99998 mod 100000 = 5`.

**Example 8.16** (Free-running counters across the 2^32 wrap). Both
counters start at `UINT32_MAX − 3`, so the wrap happens within the first
four pushes. When the ring is full the oldest value is dropped:

```text
--- Example 8.16: Free-running counters across the 2^32 wrap
start 4294967292; after 64 pushes: head 52, tail 60, size = tail - head = 8
window holds pushes 56..63: yes
capacity 10: counter 4294967295 -> slot 5, counter 0 -> slot 0 (should be 6)
```

`tail = 4294967292 + 64 − 2³² = 60`, and the size is checked after every
push. The last line shows why the capacity must be a power of two: the slot
`counter % CAP` is consistent across the wrap only if `CAP` divides 2³².
For 10, `2³² mod 10 = 6`, so the slot jumps from 5 to 0 instead of 6.

A subtlety of the integer promotions
([§1.3.2](01-fundamentals.md#132-promotions-and-the-usual-arithmetic-conversions)): here `uint32_t` is
`unsigned int`. On a machine with 64-bit `int`, both operands would be
promoted to *signed* `int` and `tail − head` could be negative; writing
`(uint32_t)(tail − head)` is correct everywhere.

#### A Lock-Free Single-Producer, Single-Consumer Ring

With free-running counters the producer writes only `tail` and the
consumer only `head`. With one thread of each, the ring needs no lock,
provided each thread sees the other's writes in order. Two threads accessing
an ordinary variable, one writing, without ordering, is a *data race* and
undefined behaviour (C11 §5.1.2.4p25); `<stdatomic.h>` (C11 §7.17) supplies
atomic loads and stores with *release* and *acquire* ordering:

```c
static bool spsc_push(SpscRing *r, int x)
{
    uint32_t t = atomic_load_explicit(&r->tail, memory_order_relaxed);
    uint32_t h = atomic_load_explicit(&r->head, memory_order_acquire);
    if (t - h == SPSC_CAP) return false;                  /* full */
    r->buf[t & (SPSC_CAP - 1)] = x;
    atomic_store_explicit(&r->tail, t + 1, memory_order_release);
    return true;
}
```

The release store of `tail` publishes the slot written before it: a
consumer whose acquire load sees the new `tail` sees the value in `buf`.
Symmetrically, the consumer release-stores `head` after reading the slot.
The Linux kernel's `kfifo` works this way.

**Example 8.17** (A lock-free single-producer, single-consumer ring). A
producer thread created with C11 `<threads.h>` (C11 §7.26) sends
1, 2, …, 200000 through a 64-slot ring; the main thread receives them:

```text
--- Example 8.17: A lock-free single-producer, single-consumer ring
200000 values through a 64-slot ring: sum 20000100000 (n(n+1)/2 = 20000100000), order preserved: yes
```

The ring wraps over three thousand times with no value lost, duplicated
or reordered. (`<threads.h>` is optional; an implementation without it
defines `__STDC_NO_THREADS__`. glibc has it since 2.28.) Two producers could
claim the same `tail`, so multi-producer queues need compare-and-swap.

#### Exercises

**Exercise 8.15.** Free-running counters read `head = 4294967290` and
`tail = 5`. How many items are in the ring?

<details><summary>Answer</summary>

`tail − head = 5 − 4294967290 mod 2³² = 5 + 6 = 11`: `head` is 6 short of
2³², and `tail` is 5 past the wrap.

</details>

**Exercise 8.16.** Convert the course `Queue` to free-running `uint32_t`
counters with a power-of-two mask. What must change if `QUEUE_CAPACITY`
becomes 10?

<details><summary>Answer</summary>

`enqueue`: if `tail − head == CAP` fail, else
`items[tail++ & (CAP − 1)] = v`. `dequeue`: if `tail == head` fail, else
`*out = items[head++ & (CAP − 1)]`. With 10 slots, `2³² mod 10 ≠ 0`, so
the slot index jumps at the wrap; the counters must be reduced modulo 10
(a branch `if (++i == 10) i = 0;` or `%`) and the size kept separately, or
the course's `head` + `size` design kept.

</details>

**Exercise 8.17.** In `spsc_push`, why may the load of `tail` be
`memory_order_relaxed`, while the load of `head` must be acquire?

<details><summary>Answer</summary>

Only the producer writes `tail`, so it always sees its own latest value; no
other thread's writes need ordering. `head` is written by the consumer, and
the acquire load pairs with the consumer's release store, guaranteeing that
the consumer's read of the slot happened before the producer overwrites it.

</details>

### 8.2.4 The Ring as a Delay Line

In signal processing a ring buffer is a *delay line*, the memory of the
last `N` samples a digital filter needs.

#### The Moving Average and Its Spectral Zeros

An `N`-tap *moving average* outputs the mean of the last `N` samples,
`y[n] = (x[n] + x[n−1] + … + x[n−N+1])/N`. A *running sum* costs two
operations per sample instead of `N`: add the sample entering the window,
subtract the one leaving it, which the ring still holds. In the language of the *z-transform*, where `z^{−1}` means "delay by one
sample", the filter's transfer function is

    H(z) = (1/N) · (1 − z^{−N}) / (1 − z^{−1}).

Its *zeros* are the roots of `z^N = 1` other than `z = 1`: the
frequencies `f = k·f_s/N` for `k = 1, …, N − 1`, with `f_s` the sampling
rate. (The root `z = 1` cancels against the denominator, so a constant
passes with gain 1.) There the window holds whole periods, which sum to
zero. Elsewhere the gain is `|H(f)| = |sin(πfN/f_s) / (N sin(πf/f_s))|`.

**Example 8.18** (An 8-tap moving average on a ring). The free-running ring
of Example 8.16 holds 32 sawtooth samples, then a cosine at `f_s/8`; the
running sum is compared at every step with a direct sum. Two other
frequencies test the gain formula:

```text
--- Example 8.18: An 8-tap moving average on a ring
ring tail wrapped to 60; running-sum vs direct max err 1.78e-15
8-tap moving average of a fs/8 cosine: max |y| = 3.89e-16 (a spectral zero)
f = fs/4 : |H| = 0.0000, max |y| = 0.0000
f = fs/16: |H| = 0.6407, max |y| = 0.6284
```

The `f_s/8` and `f_s/4` tones (`k = 1` and `k = 2`) are nulled to rounding
level, `3.9·10⁻¹⁶`. At `f_s/16` the gain is `1/(8 sin(π/16)) = 0.6407`;
the largest output, 0.6284, is smaller by `cos(π/16)` because the filter
delays the wave by 3.5 samples, so the samples straddle the peaks. The
running sum drifts from the direct sum by `1.78·10⁻¹⁵`, since every
addition rounds; over a long run that accumulates, so a floating-point
running sum should be recomputed now and then.

#### Integrators That Overflow on Purpose

Integer arithmetic escapes that drift. The *CIC* (cascaded
integrator–comb) filter of Hogenauer (1981), used in radio receivers,
computes the moving sum with an *integrator* `I[n] = I[n−1] + x[n]` and a
*comb* `y[n] = I[n] − I[n−N]`. The integrator grows without bound and must
overflow, which is harmless in unsigned arithmetic: the difference is exact
modulo 2³², so if the true window sum is below 2³² the wrapped result *is*
the true sum. It is the free-running counter argument again.

**Example 8.19** (Integer integrators that overflow on purpose). A hundred
thousand random 24-bit samples through a `uint32_t` integrator and an 8-tap
comb, compared with a directly computed window sum:

```text
--- Example 8.19: Integer integrators that overflow on purpose
100000 samples < 2^24: integrator wrapped 195 times; comb output vs direct sum: 0 mismatches
```

Eight 24-bit samples sum to less than 2²⁷, so every output is exact. With
a signed `int` integrator the first overflow would be undefined behaviour
(C11 §6.5p5); this is the defined unsigned wrap of [Chapter 1](01-fundamentals.md), used on
purpose.

#### Exercises

**Exercise 8.18.** A 5-tap moving average runs at `f_s = 1000` Hz. Which
frequencies does it null? What is its gain at `f_s/10 = 100` Hz?

<details><summary>Answer</summary>

Zeros at `k·1000/5` Hz for `k = 1, …, 4`: 200, 400, 600 and 800 Hz (600
and 800 are aliases of 400 and 200 above the Nyquist frequency of 500 Hz).
At 100 Hz the gain is `sin(π/2)/(5 sin(π/10)) = 1/(5 · 0.3090) = 0.6472`.

</details>

**Exercise 8.19.** A CIC filter has 16-bit input samples (`0 ≤ x < 2¹⁶`)
and a comb of length `N = 1024`. What is the narrowest unsigned integrator
that is still exact?

<details><summary>Answer</summary>

The window sum is below `1024 · 2¹⁶ = 2²⁶`, so the arithmetic must be exact
modulo at least 2²⁶: a 26-bit register suffices, and in C `uint32_t`.
Hogenauer's rule for `M` cascaded stages generalizes this to
`B_in + M·log₂ N` bits.

</details>

**Exercise 8.20.** Why does the floating-point running sum drift while the
integer one does not, even though both add and subtract the same samples?

<details><summary>Answer</summary>

Floating-point addition rounds to 53 significant bits, so `(s + a) − a`
need not equal `s`, and the errors accumulate like a random walk. Integer
addition modulo 2³² is exact, so a later subtraction restores the value bit
for bit.

</details>

## 8.3 Caches: Why Layout Beats Big-O

Big-O notation treats every memory access as equally expensive. On a
modern processor that is wrong by two orders of magnitude, and the error
decides between data structures more often than the asymptotics do. This sub
chapter explains the memory hierarchy, measures its effect on the course's
list, and shows the layouts production code uses.

### 8.3.1 The Memory Hierarchy

The processor reads memory in whole lines into small, fast *caches*, and
how well a structure uses those lines sets its speed.

#### Cache Lines and Density

Between the registers and main memory (DRAM) sit several levels of cache:
on a typical x86-64 core a 32–48 KiB *L1* cache with a latency of about 4
cycles, a private *L2* of 1–2 MiB at about 14 cycles, and a shared *L3* of
tens of MiB at 40–70 cycles. A load that misses all of them goes to DRAM and
takes about 80–120 ns, several hundred cycles at 3 GHz, the time for several
hundred instructions. Memory moves between these levels in units of 64
bytes, the *cache line*: asking for one `int` brings in its 15 neighbours
too. (Drepper (2007) gives the full picture.)

In a library, L1 is the book open on your desk, L2 the shelf beside you,
L3 your floor's stacks, and DRAM the off-site store, where a request takes a
day and returns a box of 64 pages. If the next page is in the same box it is
free; if every page is in a different box, you wait a day per page.

The first consequence is *density*: how many useful values arrive per line.

**Example 8.20** (Values per cache line). For the three layouts of
[§8.1.3](08-data-structures.md#813-what-a-list-costs):

```text
--- Example 8.20: Values per cache line
per 64-byte line: 16 ints in an array, 4 ListNodes in a pool, 2 ListNodes malloc'd one by one
lines touched to sum 2^22 values: 262144, 1048576, 2097152
```

A "pool" is one array of `ListNode`s, 16 bytes apart; one-by-one
allocation uses 32-byte chunks. Even at best a list moves four times the
memory of an array.

#### Prefetching, Dependency Chains and Little's Law

Density alone predicts a factor of 4 to 8. The measured factor is far
larger, for two further reasons.

*Prefetching.* When loaded addresses advance in a regular stride, the
hardware fetches the following lines before they are requested. Arrays are
the ideal case; a list whose nodes lie in memory in list order benefits too;
scattered nodes give the prefetcher nothing to predict.

*Dependency chains.* In `s += a[i]` every address is known in advance, so
the processor issues many loads at once: *memory-level parallelism*. In
`p = p->next` the next address *is the result* of the current load, so each
step waits the full latency, often plus a *TLB miss* (the cache of page
translations; scattered nodes touch many pages).

The two cases are related by *Little's law*, from queueing theory:

    throughput = (requests in flight) / latency.

With a DRAM latency of 100 ns and one request in flight, a pointer chase
completes one node per 100 ns. A streaming loop with ten line requests in
flight completes ten lines per 100 ns, and each line carries 16 `int`s.

**Example 8.21** (Little's law for a pointer chase). Representative
numbers, not a measurement:

```text
--- Example 8.21: Little's law for a pointer chase
latency 100 ns = 300 cycles at 3 GHz
pointer chase, 1 miss in flight : 100.000 ns per element
array stream, 10 lines in flight: 0.625 ns per element (160x faster)
```

The factor 160 is density (16 per line) times parallelism (10 in flight).
Real cores sustain more misses in flight, and with prefetching a streaming
sum is limited by bandwidth, not latency.

#### Exercises

**Exercise 8.21.** How many 64-byte lines must be read to sum 10⁶
`double`s in an array, and to sum 10⁶ `int`s in separately `malloc`ed
`ListNode`s?

<details><summary>Answer</summary>

Array: `10⁶ · 8 / 64 = 125,000` lines. List: two nodes per line, so
`500,000` lines, four times as many, and with no prefetching if the nodes
are scattered.

</details>

**Exercise 8.22.** Predict the time to traverse a shuffled list of 2²²
nodes on a machine with 120 ns DRAM latency, assuming every node misses.

<details><summary>Answer</summary>

`2²² · 120 ns = 4,194,304 · 1.2·10⁻⁷ s ≈ 0.503 s`, i.e. 120 ns per node.
The course's measurement, 116 ns per node, matches this model.

</details>

**Exercise 8.23.** Explain why `for (i = 0; i < n; i++) s += a[idx[i]];`
with a random permutation `idx` is typically much faster than a shuffled
list traversal, although both access memory randomly.

<details><summary>Answer</summary>

The addresses `a + idx[i]` do not depend on values loaded from `a`, so
many misses overlap and the cost per element is latency divided by the
number in flight. In the list each address depends on the previous load.

</details>

### 8.3.2 Measuring Array Against List

[§8.3.1](08-data-structures.md#831-the-memory-hierarchy) predicts an ordering: array, then list in memory order, then
scattered list far behind.

#### Shuffling Without Bias

To scatter the list, its nodes are linked in a random *permutation* of
the indices. The correct algorithm is the
*Fisher–Yates shuffle* (Knuth's Algorithm P): for `i` from `n − 1` down to
1, swap element `i` with a uniformly chosen element `j` in `0..i`.

```c
for (uint32_t i = N - 1; i > 0; i--) {
    uint32_t j = (uint32_t)(rng_next() % (i + 1));
    uint32_t t = perm[i]; perm[i] = perm[j]; perm[j] = t;
}
```

The choice for position `i` has `i + 1` options, so there are
`n · (n−1) · … · 2 = n!` equally likely paths, one per permutation. A
tempting variant swaps every position with `j` chosen from the *whole*
range `0..n−1`. That gives `nⁿ` equally likely paths, and since `nⁿ` is not
divisible by `n!` for `n ≥ 3`, the `n!` permutations cannot all be equally
likely.

**Example 8.22** (Fisher-Yates against the naive shuffle). For `n = 3`
every path can be enumerated, which turns the probability argument into a
count:

```text
--- Example 8.22: Fisher-Yates against the naive shuffle
permutation     012 021 102 120 201 210
Fisher-Yates      1   1   1   1   1   1   (of 6 paths)
naive swap-any    4   5   5   5   4   4   (of 27 paths)
```

The naive shuffle gives three permutations probability 5/27 and three
4/27. (A far smaller *modulo bias* remains in `rng_next() % (i + 1)`, which
favours small remainders unless `i + 1` divides 2⁶⁴; it is of order
`n/2⁶⁴`.)

#### Three Traversals of the Same Data

The experiment stores the 2²² values `i mod 1024` as an `int` array, a pool
of `ListNode`s linked in memory order, and the same pool relinked in
shuffled order, and times the best of three sums of each.

**Example 8.23** (Array, list in order, list shuffled). The program prints
the sums and the orderings, not the timings, which vary from machine to
machine:

```text
--- Example 8.23: Array, list in order, list shuffled
sum of 2^22 ints: array 2145386496, list in order 2145386496, list shuffled 2145386496
the shuffle is a permutation of 0..2^22-1: yes
list shuffled slower than list in order: yes
list shuffled more than 3x slower than the array: yes
```

The sum is `4096 · (0 + 1 + … + 1023) = 4096 · 523776 = 2,145,386,496`
all three ways. The course records one run on the book's platform, under
AddressSanitizer (which inflates the numbers but keeps the shape): 1.53 ns
per element for the array, 2.99 for the list in order, 116.10 for the
shuffled list. 116 ns is a DRAM round trip per node, 76 times the array;
without the sanitizer the ratio grows to hundreds. The in-order list makes
as many dereferences as the shuffled one yet is about 40 times faster,
because its addresses are sequential. The asymptotic costs are identical;
the *layout* decides.

#### Exercises

**Exercise 8.24.** Prove that the naive shuffle is biased for every
`n ≥ 3` by showing that `n!` does not divide `nⁿ`.

<details><summary>Answer</summary>

`n − 1` divides `n!` (for `n ≥ 3`, `n − 1 ≥ 2`), but `gcd(n − 1, n) = 1`,
so `n − 1` shares no prime factor with `nⁿ`. Hence `n!` does not divide
`nⁿ`, and the `nⁿ` equally likely paths cannot be spread evenly over `n!`
outcomes. For `n = 4`: `4⁴ = 256` paths over 24 permutations.

</details>

**Exercise 8.25.** Run the experiment on your own machine (the code is in
`theory_examples.c`). Then add `__builtin_prefetch(p->next->next)` inside
the shuffled-list loop. Why can it help at most about a factor of two?

<details><summary>Hint</summary>

To prefetch `p->next->next` the processor must already have `p->next`,
which itself was a miss. The prefetch overlaps at most two misses instead of
one. Converting the data to an array is the real fix.

</details>

**Exercise 8.26.** The in-order list touches 4 times as many lines as the
array but measured only about twice as slow. Give a reason.

<details><summary>Answer</summary>

Both traversals are sequential, so both are prefetched and run near memory
bandwidth or the instruction rate rather than at latency. The list's extra
work per element (a dependent load of `next`) costs a few cycles from L1,
since the prefetcher already brought the line in.

</details>

### 8.3.3 What Production Code Does

Production code uses arrays, open-addressing hash tables, B-trees and
structure-of-arrays layouts for the reason Example 8.23 shows. A list is
worth its cost for `O(1)` splicing with stable addresses, and even then it
avoids the allocator's price.

#### Arrays of Structures and Structures of Arrays

A simulation of particles naturally declares one struct per particle and an
array of them, an *array of structures* (AoS):

```c
typedef struct {
    double x, y, z;
    int id;
    bool alive;
} ParticleAoS;
```

A loop that reads only `x` still drags every particle's `y`, `z`, `id`,
`alive` and padding through the cache. The alternative is a *structure of
arrays* (SoA): one array per field, `double x[N], y[N], z[N]; int id[N];`.
A loop over `x` then streams only `x`.

**Example 8.24** (Array of structures against structure of arrays). The
struct's size includes 3 bytes of tail padding, the layout rules of
[§6.2.2](06-structs-enums-unions.md#622-the-layout-rules):

```text
--- Example 8.24: Array of structures against structure of arrays
sizeof(ParticleAoS) = 32 (29 bytes of fields, 3 of padding)
bytes streamed to sum x over 1000 particles: AoS 32000, SoA 8000
```

SoA moves a quarter of the bytes, and contiguous `double`s suit the
processor's vector (SIMD) instructions. AoS wins when a loop uses all the
fields together. Data-frame libraries are SoA: each column is one array.

#### Intrusive Lists and container_of

Systems code puts the link *inside* the object, an *intrusive list*, as
the Linux kernel's `struct list_head` does: no extra `malloc`, and one
object can sit on several lists with one link member per list.

```c
typedef struct Link { struct Link *next; } Link;
typedef struct {
    int id;
    char name[16];
    Link link;          /* the list lives inside the object */
} Task;
#define CONTAINER_OF(ptr, type, member) \
    ((type *)(void *)((char *)(ptr) - offsetof(type, member)))
```

Walking the list yields `Link *` pointers; `CONTAINER_OF` subtracts the
member's offset to recover the enclosing `Task`. The arithmetic is done on
`char *`, because `char` pointers step in single bytes. Strictly, C11
§6.3.2.3p7 promises only that a `char *` can walk through the bytes of the
object it points into; `CONTAINER_OF` relies on the enclosing `Task` counting
as that object, which every mainstream compiler honours and much systems
code assumes. When the link is the *first* member, C11 §6.7.2.1p15 makes the
conversion fully portable: a pointer to a struct, suitably converted, points
to its first member and vice versa.

**Example 8.25** (An intrusive list and container_of). Three tasks linked
through their embedded `link` members:

```text
--- Example 8.25: An intrusive list and container_of
offsetof(Task, link) = 24
walk: 1:parse 2:compile 3:link
```

The offset is 24: `id` takes 4 bytes, `name` 16 (ending at 20), and `link`
needs 8-byte alignment. No `malloc` was called.

#### Index-Linked Lists

A third technique replaces pointers by *indices* into one array. A node
holds its value and the index of the next node; a sentinel index such as
`UINT32_MAX` plays the role of `NULL`.

```c
typedef struct {
    int32_t value;
    uint32_t next;      /* index of the next node; NIL ends the list */
} IdxNode;
```

The list is one allocation, freed with one `free`; 4-byte indices shrink
the node to 8 bytes; and indices survive `realloc` of the pool and can be
written to a file, which pointers cannot.

**Example 8.26** (A list linked by indices). A pool of 1000 nodes linked
in the order 0, 2, 4, …, 998, 1, 3, …, 999:

```text
--- Example 8.26: A list linked by indices
sizeof(IdxNode) = 8, 8 per 64-byte line; 1000 nodes, sum 499500, one free() for all
```

The sum `0 + 1 + … + 999 = 499,500` confirms every node was visited once.
Eight nodes per line is four times the density of separately allocated
nodes; arena allocators and B-tree pages use the same idea.

#### Exercises

**Exercise 8.27.** Reorder the members of
`struct { bool alive; double x; int id; double y; }` to minimize its size.
Give both sizes.

<details><summary>Answer</summary>

As written: `alive` at 0, 7 bytes padding, `x` at 8, `id` at 16, 4 bytes
padding, `y` at 24, total 32. Ordered by decreasing alignment,
`{ double x, y; int id; bool alive; }`: 8 + 8 + 4 + 1 = 21, rounded up to
the 8-byte alignment, 24.

</details>

**Exercise 8.28.** Write `list_remove(Link **head, Link *item)` for the
intrusive list. Why does it need no `free`?

<details><summary>Answer</summary>

Use the pointer-to-pointer cursor: walk `cur` from `head` until
`*cur == item`, then `*cur = item->next`. No `free`, because the list never
allocated anything: it only threads through objects owned elsewhere.
Freeing the containing object is the owner's job, and the object must be
removed from every list before it is freed.

</details>

**Exercise 8.29.** In the index-linked list, the pool grows with
`realloc`. What would break if nodes held `IdxNode *` pointers instead of
indices?

<details><summary>Answer</summary>

`realloc` may move the block. Every stored pointer would then point into
freed memory (dangling), while indices stay valid relative to the new base
address.

</details>

## 8.4 Trees and Hash Tables

Trees and hash tables answer "where is the value with this key?" faster
than a linear scan. The course implements the simplest of each family, an
unbalanced binary search tree and a chained hash table, and each taught a
lesson while the course was being checked.

### 8.4.1 Binary Search Trees

A tree keeps its keys in order; its speed depends entirely on its shape.

#### The Ordering Invariant and Recursive Insert

```c
typedef struct TreeNode {
    int value;
    struct TreeNode *left;
    struct TreeNode *right;
} TreeNode;
```

The *BST invariant*: every value in a node's left subtree is smaller than
the node's, every value in its right subtree larger. Searching is a game of
"higher or lower" that discards a subtree per step, the binary search of
[§9.1.2](09-algorithms.md#912-binary-search-and-its-invariant) as a data
structure. `bst_insert` returns the (possibly new) root
of its subtree, so the recursion relinks on the way back:

```c
static TreeNode *bst_insert(TreeNode *root, int value)
{
    if (root == NULL) {
        TreeNode *node = malloc(sizeof *node);
        if (node == NULL) return NULL;
        node->value = value;
        node->left = node->right = NULL;
        return node;
    }
    if (value < root->value) {
        root->left = bst_insert(root->left, value);
    } else if (value > root->value) {
        root->right = bst_insert(root->right, value);
    }
    return root;
}
```

Duplicates fall through both tests and are ignored. This "return the new
subtree" style and the `ListNode **` style of [§8.1.1](08-data-structures.md#811-nodes-heads-and-the-empty-list) both let a
function replace a pointer the caller owns. If `malloc` fails, the `NULL`
lands in a child pointer that was already `NULL`, so nothing is lost, but
the failure is silent; a production version would report it.

**Example 8.27** (The course BST). The course's `demo_bst` inserts seven
values chosen to give a perfectly balanced tree:

```text
--- Example 8.27: The course BST
inserted       : [50, 30, 70, 20, 40, 60, 80]
in-order       : 20 30 40 50 60 70 80 (sorted!)
contains 40    : yes
contains 55    : no
height         : 3
```

An *in-order traversal* (left, node, right) visits a BST's values in sorted
order. The *height*, the number of nodes on the longest root-to-leaf path,
is 3, the minimum for `2³ − 1 = 7` nodes. `bst_free` works in *post-order*,
children first, because a freed node's `left` and `right` may not be read.

#### Insertion Order Decides the Shape

The BST has no balancing logic, so its shape is whatever the insertion
order makes it. Sorted keys each go right of the last node: a linked list of
height `n`, with `O(n)` operations. Random order gives an expected average
depth near `2 ln n ≈ 1.39 log₂ n`; precisely, with the root at depth 0,

    E[average depth] = 2(1 + 1/n)H_n − 4,   H_n = 1 + 1/2 + … + 1/n,

and the expected height is `α ln n − β ln ln n + O(1)`, with
`α ≈ 4.311` and `β ≈ 1.953` (Devroye 1986; Reed 2003).

**Example 8.28** (Insertion order decides the shape). The keys
0, 1, …, 1022 inserted in sorted order, in a shuffled order, and in the order
that builds a perfect tree (each subrange's midpoint first):

```text
--- Example 8.28: Insertion order decides the shape
BST of 1023 keys: height 1023 sorted, 24 shuffled, 10 perfect
mean depth      : 511.00 sorted, 11.00 shuffled, 8.01 perfect
random-BST theory: mean depth 2(1+1/n)H_n - 4 = 11.03; height ~ 4.311 ln n - 1.953 ln ln n = 26.1
```

The shuffled tree's mean depth, 11.00, matches the theory's 11.03; the
perfect tree's is `(8·2¹⁰ + 2)/1023 = 8.01`; the sorted tree's is
`(0 + 1 + … + 1022)/1023 = 511`, 46 times the shuffled tree's, and a
search costs one comparison per level. The shuffled
height, 24, is below the formula's 26.1; the leading term alone,
`4.311 ln 1023 = 29.9`, overestimates more, because the `ln ln n`
correction is still large at this size.

Sorted input is not exotic: it is what loading a sorted file produces.
*Self-balancing* trees (AVL, red-black) rotate nodes to keep the height
below about `1.44 log₂ n` or `2 log₂ n`; B-trees add the cache-friendliness
of [§8.3](08-data-structures.md#83-caches-why-layout-beats-big-o). A degenerate tree has another hazard: `bst_insert`,
`bst_height` and `bst_free` recurse once per level, and a million levels
overflow the default 8 MiB stack. The standard sets no recursion limit; the
platform does.

#### Exercises

**Exercise 8.30.** Insert 8, 3, 10, 1, 6, 14, 4, 7, 13 into an empty
course BST. Draw the tree, give its height and its in-order output.

<details><summary>Answer</summary>

Root 8; left 3 (children 1 and 6, and 6 has children 4 and 7); right 10
(right child 14, whose left child is 13). Height 4 (8–3–6–4, or
8–10–14–13). In-order: `1 3 4 6 7 8 10 13 14`.

</details>

**Exercise 8.31.** Of the six insertion orders of the keys 1, 2, 3, how
many give a tree of height 3?

<details><summary>Answer</summary>

Four. Only the orders starting with 2 (`2 1 3` and `2 3 1`) give the
balanced tree of height 2; every order starting with 1 or 3 gives a path.
So even for three keys, a random order yields a degenerate tree with
probability 2/3, which is why balance cannot be left to chance for small
subtrees either.

</details>

**Exercise 8.32.** Write an iterative `bst_insert` using a `TreeNode **`
cursor, in the style of `list_delete`.

<details><summary>Answer</summary>

```c
TreeNode **cur = &root;
while (*cur != NULL) {
    if (value == (*cur)->value) return root;
    cur = (value < (*cur)->value) ? &(*cur)->left : &(*cur)->right;
}
*cur = malloc(sizeof **cur);
if (*cur != NULL) { (*cur)->value = value; (*cur)->left = (*cur)->right = NULL; }
return root;
```

It uses constant stack space whatever the tree's shape.

</details>

### 8.4.2 The Macro That Made Height Exponential

While the course's examples were being written, the program building the
1023-node sorted tree of Example 8.28 never finished, because of one line of
`bst_height`.

#### Counting the Calls

The original code was

```c
return 1 + MAX(bst_height(root->left), bst_height(root->right));
```

with the course's macro `#define MAX(a, b) ((a) > (b) ? (a) : (b))`, whose
pitfalls [§12.2.1](12-advanced-topics.md#1221-macro-expansion-and-its-pitfalls)
catalogues. A
function-like macro is not a function: the preprocessor substitutes its
arguments as *text* (C11 §6.10.3), so the line becomes

```c
return 1 + ((bst_height(root->left)) > (bst_height(root->right))
            ? (bst_height(root->left)) : (bst_height(root->right)));
```

The conditional operator evaluates its first operand and then exactly one
of the other two (C11 §6.5.15p4), so both heights are computed once for the
comparison and the larger one *again* for the result. On a right-leaning
chain of `n` nodes the right subtree always wins, so with `C(n)` the number
of calls for a chain of `n` nodes,

    C(n) = 1 + C(0) + 2·C(n − 1),   C(0) = 1,

whose solution is `C(n) = 3·2ⁿ − 2`. The corrected function stores the two
heights in variables first and makes `C(n) = 2n + 1` calls, one per node
and one per empty child. On a perfect tree the two subtrees tie, the
second (right) one is re-evaluated, and the recurrence is
`C(h) = 1 + 3·C(h − 1)`, giving `(3^{h+1} − 1)/2`: superlinear,
`n^{log₂ 3} ≈ n^{1.585}`, but not exponential in `n`.

**Example 8.29** (Counting the calls of a macro-based height). Both
versions, with a call counter, on chains and on perfect trees:

```text
--- Example 8.29: Counting the calls of a macro-based height
tree              nodes  height  calls with MAX(f(l), f(r))  calls fixed
chain (sorted)       10      10                        3070           21
chain (sorted)       20      20                     3145726           41
perfect               7       3                          40           15
perfect            1023      10                       88573         2047
```

Every number matches its formula: `3·2¹⁰ − 2 = 3070`, `3·2²⁰ − 2 =
3,145,726`, `(3⁴ − 1)/2 = 40`, `(3¹¹ − 1)/2 = 88,573`. The course demo's
perfect 7-node tree costs 40 calls instead of 15, which nobody notices; that
is how the bug survived. For the 1023-node chain the count, `3·2¹⁰²³ − 2`,
has 309 digits.

#### Functions Instead of Function-Like Macros

The general rule: a macro argument with a side effect or a cost may be
evaluated zero, one or several times. The classic small demonstration is
`MAX(i++, j)`. It is *not* undefined behaviour, because the conditional
operator has a sequence point after its first operand, but it increments `i`
twice when `i` wins:

**Example 8.30** (Arguments with side effects). The macro against a
function doing the same comparison:

```c
static inline int imax(int a, int b) { return a > b ? a : b; }
```

```text
--- Example 8.30: Arguments with side effects
MAX(i++, j)  with i = 5, j = 3: result 6, i is now 7
imax(i++, j) with i = 5, j = 3: result 5, i is now 6
```

A function evaluates each argument once, and `inline` costs nothing after
optimization. Macros remain for what functions cannot do, such as
`ARRAY_LEN`, which needs the argument's array type before it decays
([§12.2.2](12-advanced-topics.md#1222-safer-alternatives-to-function-like-macros)). The course's fix keeps the macro and evaluates the calls
first:

```c
int left = bst_height(root->left);
int right = bst_height(root->right);
return 1 + MAX(left, right);
```

A duplicated expensive call is a bug even when it changes nothing: cost is
a side effect too.

#### Exercises

**Exercise 8.33.** How many calls does the macro-based `bst_height` make
on a chain of 30 nodes? At 2 ns per call, how long does it take?

<details><summary>Answer</summary>

`3·2³⁰ − 2 = 3,221,225,470` calls, about 6.4 seconds, against 61 calls for
the fixed version.

</details>

**Exercise 8.34.** With `int i = 2, j = 5;`, what are the result of
`MIN(i++, j)` and the final value of `i`?

<details><summary>Answer</summary>

`MIN(a, b)` is `((a) < (b) ? (a) : (b))`. `i++ < j` compares 2 < 5 (true)
and leaves `i = 3`; the second operand `i++` is then evaluated, yielding 3
and leaving `i = 4`. Result 3, `i = 4`.

</details>

**Exercise 8.35.** On a left-leaning chain (keys inserted in decreasing
order), how many calls does the macro version make? Does the asymmetry of
`MAX` matter here?

<details><summary>Answer</summary>

Now the left subtree is the deeper one, so `a > b` is true and the
*first* argument is re-evaluated, while the right argument (an empty tree)
is evaluated once. The recurrence is the same, `C(n) = 2 + 2·C(n − 1)`,
so again `3·2ⁿ − 2`. The asymmetry shows only on ties, which re-evaluate
the right argument.

</details>

### 8.4.3 Hash Tables with Separate Chaining

A hash table turns a key into an array index with a *hash function*, so a
lookup goes straight to the right place. Its speed depends on the hash
spreading keys evenly.

#### Buckets, Chains and Ownership

```c
#define HASH_BUCKETS 16

typedef struct HashEntry {
    char *key;                 /* heap-owned copy of the key */
    int value;
    struct HashEntry *next;
} HashEntry;

typedef struct {
    HashEntry *buckets[HASH_BUCKETS];
} HashTable;
```

Each of the 16 *buckets* heads a linked list, a *chain*, of the entries
whose key hashes there; keys that *collide* share a chain. Lookup computes
`hash_string(key) % HASH_BUCKETS` and walks one chain with `strcmp`.
Python's `dict` uses *open addressing* instead, storing entries in the array
itself and probing other slots on a collision, which avoids the per-entry
`malloc` and the pointer chase of [§8.3](08-data-structures.md#83-caches-why-layout-beats-big-o).

`hash_put` stores its own copy of the key, made with `my_strdup` from
[Chapter 7](07-dynamic-memory.md). The table *owns* the copy and frees it in `hash_remove` and
`hash_free`; storing the caller's pointer would leave it dangling once the
caller's buffer was reused or freed.

**Example 8.31** (The course hash table). The course's `demo_hash_table`
inserts three people, updates one, looks up a missing key and removes one:

```text
--- Example 8.31: The course hash table
bob   -> 26 (updated from 25)
alice -> 30
dave  -> not found
alice after remove -> not found
```

Putting an existing key updates it in place; the program finds one entry
in `bob`'s chain. `hash_get` returns presence and delivers the value through
an out-parameter, like `stack_pop`.

#### The djb2 Hash and Why Every Anagram Collides

The course hashes with Bernstein's *djb2*:

```c
static unsigned long hash_string(const char *key)
{
    unsigned long h = 5381;
    for (const unsigned char *p = (const unsigned char *)key; *p != '\0'; p++) {
        h = h * 33 + *p;
    }
    return h;
}
```

Reduce the recurrence `h ← 33h + c` modulo 16. Since `33 = 2·16 + 1`,
`33 ≡ 1 (mod 16)`, and the recurrence becomes `h ← h + c (mod 16)`. Starting
from 5381,

    djb2(s) mod 16 = (5381 + Σ bytes of s) mod 16.

The bucket depends only on the *sum* of the bytes, so every anagram, and
every key with the same byte sum, lands in the same bucket. The same holds
for 32 buckets, since `33 ≡ 1 (mod 32)`. The `unsigned long` wraps modulo
2⁶⁴ on long keys, but 16 and 32 divide 2⁶⁴, so the argument survives.

**Example 8.32** (Why every anagram collides). Five anagrams, with their
byte sums, three bucket counts, and a hash with a final mixing step:

```text
--- Example 8.32: Why every anagram collides
key     byte sum  (5381+sum)%16  djb2%16  djb2%32  djb2%17  mixed%16
listen       655              4        4       20       16         4
silent       655              4        4       20       15         2
enlist       655              4        4       20       16         2
tinsel       655              4        4       20       10         8
inlets       655              4        4       20        6         1
distinct buckets: djb2%16 1, djb2%17 4, mixed%16 4
```

By hand: `5381 = 336·16 + 5` and `655 = 40·16 + 15`, so the bucket is
`(5 + 15) mod 16 = 4`, for all five. The last columns show two remedies. A
*prime* bucket count such as 17 helps, but only partly with this multiplier:
`33 ≡ −1 (mod 17)`, so the recurrence becomes `h ← c − h` and the bucket
depends on an *alternating* sum of the bytes. Letter order matters again,
giving four distinct buckets, but `listen` and `enlist` still collide,
because both alternating sums are 7. A *finalizer* that mixes the bits of the full 64-bit hash before reduction
(here FNV-1a followed by the 64-bit finalizer of MurmurHash3) makes every
output bit depend on every input bit, and the low 4 bits become as good as
any. The finalizer is the robust remedy; a prime modulus helps only
when the multiplier has no simple residue modulo it.

#### Load Factor, Probes and Resizing

Let a table hold `n` keys in `m` buckets. The *load factor* `α = n/m` is
the mean chain length. With a good hash, chain lengths follow
approximately a Poisson distribution with mean `α`, so a fraction
`e^{−α}` of the buckets is empty. A lookup of a missing key walks a whole
chain: `α` key comparisons (*probes*) on average. A present key shares its
chain with `(n − 1)/m` other keys on average, of which half lie ahead of it:

    probes per hit  = 1 + (n − 1)/(2m) ≈ 1 + α/2,     probes per miss ≈ α.

**Example 8.33** (Load factor and probe counts). 4096 keys `w0` … `w4095`
in 1024 buckets with the mixed hash; probes are counted exactly from the
chain lengths:

```text
--- Example 8.33: Load factor and probe counts
n = 4096 keys, m = 1024 buckets: load factor 4.00, longest chain 15, empty buckets 21
probes per hit : 3.010  (theory 1 + (n-1)/(2m) = 2.9995)
probes per miss: 3.965  (theory alpha = 4.00)
empty buckets expected m e^-alpha = 18.8
```

All three agree with theory within the scatter of one random assignment.
The longest chain, 15, is almost four times the mean: "average `O(1)`" is
about averages.

The course's fixed 16 buckets let the load factor grow without limit; at a
million keys chains average 62,500 entries. Real tables *resize*: past a
threshold (often 0.75 for open addressing, about 1 for chaining) they double
the buckets and re-insert every entry. By the doubling argument of
[§7.4.2](07-dynamic-memory.md#742-amortized-cost-and-growth-policy) the total re-insertion work over `n` insertions is below `2n`, so
insertion stays `O(1)` amortized. The hash is also a security question:
attackers who can choose colliding keys, trivial for djb2, make every
insertion `O(n)`; keyed hashes such as SipHash, used for Python's `str`,
prevent that.

#### Exercises

**Exercise 8.36.** Compute `djb2("ab")` and `djb2("ba")` by hand and show
that both land in bucket 8 of 16.

<details><summary>Answer</summary>

`djb2("ab") = (5381·33 + 97)·33 + 98 = 5,863,208` and
`djb2("ba") = (5381·33 + 98)·33 + 97 = 5,863,240`. Both are
`≡ (5381 + 97 + 98) mod 16 = 5576 mod 16 = 8`, since `5576 = 348·16 + 8`.
The two values differ by 32, so they agree modulo 16 and 32 but not modulo
64.

</details>

**Exercise 8.37.** Give the expected probes per successful and per
unsuccessful lookup at `α = 0.75` and at `α = 3`.

<details><summary>Answer</summary>

Hit: `1 + α/2` gives 1.375 and 2.5. Miss: `α` gives 0.75 and 3. At low load
a miss is cheaper than a hit, because most buckets it lands in are empty.

</details>

**Exercise 8.38.** Add resizing to the course table: store `size_t
nbuckets` and `HashEntry **buckets`, and double when `n > nbuckets`. Why can
the entries be moved to the new array without allocating or copying a
single key?

<details><summary>Hint</summary>

Allocate the new bucket array with `calloc`, then walk every old chain and
re-link each entry (by changing its `next` pointer) at the head of the chain
for `hash % new_nbuckets`; free only the old bucket array. The entries and
their owned keys stay where they are in memory: only pointers change. To
avoid rehashing, store the full hash value in each entry.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- D. E. Knuth, *The Art of Computer Programming, Vol. 2: Seminumerical
  Algorithms*, 3rd ed., Addison-Wesley, 1997.
- D. E. Knuth, *The Art of Computer Programming, Vol. 3: Sorting and
  Searching*, 2nd ed., Addison-Wesley, 1998.
- T. H. Cormen, C. E. Leiserson, R. L. Rivest and C. Stein, *Introduction
  to Algorithms*, 3rd ed., MIT Press, 2009.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat,
  2007.
- E. B. Hogenauer, *An Economical Class of Digital Filters for Decimation
  and Interpolation*, IEEE Transactions on Acoustics, Speech, and Signal
  Processing, 1981.
- L. Devroye, *A Note on the Height of Binary Search Trees*, Journal of
  the ACM, 1986.
- B. Reed, *The Height of a Random Binary Search Tree*, Journal of the
  ACM, 2003.
