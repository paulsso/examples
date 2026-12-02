# Chapter 6 — Structs, Enums and Unions

Up to this point almost every value in the book has been a single
number, a single pointer, or an array of identical elements. Real data rarely looks
like that. A student has a name, an identification number and a grade
point average; a point in the plane has two coordinates; a value read from
a configuration file may be an integer, a real number or a string. C's
answer is the **structure**, or `struct`: a type made of named members of
possibly different types, stored one after another in memory. Two smaller
tools complete the picture. An **enumeration** (`enum`) gives names to a
set of integer constants, so that a program can say `COLOR_GREEN` instead
of `1`. A **union** stores several members in the *same* bytes, only one
of which is meaningful at a time. Together they let a C programmer build
every data structure in the rest of the book, from the linked lists of
[Chapter 8](08-data-structures.md) to the "interfaces" of
[Chapter 12](12-advanced-topics.md), which are structs of function
pointers.

The chapter teaches these tools through the course's own code: `Point`
and `point_distance`, the `Student` record and `student_print`, the
`Color` enumeration and `color_name`, and the tagged union `TaggedValue`.
It also goes below the syntax, because a struct is the first C type whose
memory layout is not obvious. The compiler inserts invisible **padding**
bytes so that each member is suitably **aligned**, and the order of the
members decides how much memory is wasted: `Student` occupies 48 bytes
although its members add up to 44. You will learn the rules of the C11
standard (ISO/IEC 9899:2011) behind this, how to inspect a layout with
`sizeof`, `_Alignof` and `offsetof`, and how to pin it with
`_Static_assert`.

The last part is about a rule that surprises almost every newcomer, the
**strict aliasing** rule of C11 §6.5p7: roughly, an `int` in memory may
not be accessed through a `float *`. The optimizer relies on it, and code
that breaks it can compile into a function that returns a constant
whatever memory holds. You will see the machine code GCC produces and the
three legal ways to view the bytes of one type as another, and rebuild
the famous "fast inverse square root" without undefined behaviour.

After this chapter you can define, initialize, pass and return structs,
predict their layout on the book's platform (x86-64 Linux, GCC, glibc,
LP64), design enumerations and the switches that use them, build a tagged
union safely, and reinterpret bytes legally. The chapter builds on the
types of [Chapter 1](01-fundamentals.md), the calling convention of
[Chapter 2](02-functions.md), the strings of [Chapter 3](03-arrays-strings.md) and the
pointers of [Chapter 5](05-pointers.md). Every number below is checked
by `book/examples/ch06.c`.

## 6.1 Structures: Grouping Related Data

A struct is the C way of saying "these values belong together". This sub
chapter declares, initializes, accesses, copies, passes and compares
structs, and ends with structs that refer to themselves.

### 6.1.1 Declaring and Initializing Structs

Declaring a struct creates a new type; initializing an object of that type
fills in its members. C offers several ways to do both, and choosing the
right one prevents a whole class of bugs.

#### Struct Types, Tags and typedef

A *structure type* is, in the words of C11 §6.2.5p20, "a sequentially
allocated nonempty set of member objects", each with a name and a type.
The simplest declaration names the type with a *tag*:

```c
struct point {
    double x;
    double y;
};

struct point p;          /* an object of type struct point */
p.x = 3.0;               /* the member-access operator "." */
p.y = 4.0;
```

The tag `point` lives in its own *name space* (C11 §6.2.3p1), separate from
ordinary identifiers, so the type is written `struct point` every time;
`point p;` alone is an error, unlike a class name in C++ or Python. A
`typedef` creates an alias in the ordinary name space. The course's `main.c` uses an anonymous struct with a typedef:

```c
typedef struct {
    double x;
    double y;
} Point;

static double point_distance(Point a, Point b)
{
    double dx = a.x - b.x;
    double dy = a.y - b.y;
    return sqrt(dx * dx + dy * dy);
}
```

Both styles are common; the Linux kernel avoids struct typedefs, most
application code uses them. A struct that refers to itself, such as a
list node, needs a tag, because the typedef name does not exist yet
inside the braces ([§6.1.4](06-structs-enums-unions.md#614-self-referential-and-flexible-structs)).

Compare a Python `dataclass` with fields `x` and `y`: that object lives
on the heap, is reached through a reference, carries its type at run
time, and can grow new attributes. A C struct is exactly the bytes of its
members at fixed offsets known to the compiler, with no hidden header,
type tag or methods. A `Point` is sixteen bytes holding two `double`s and
nothing else, which is why structs are cheap enough to use by the
million.

**Example 6.1** (The course's Chapter 6 demo). The course's
`demo_structs` exercises every type of this chapter once:

```text
--- Example 6.1: The course's Chapter 6 demo
distance from (0,0) to (3,4) = 5.0
Student { name: Alice    id: 1001, gpa: 3.85 }
Student { name: Bob      id: 1002, gpa: 3.42 }
enum Color value 1 is "green"
union sizes: int=4 double=8 ptr=8, union itself=8 (max of members)
tagged value 0: int 42
tagged value 1: double 3.142
tagged value 2: string "hello"
```

The first line is `point_distance` on the 3-4-5 triangle; the program
checks that it is exactly 5.0, as `sqrt(25.0)` is exact in IEEE 754. The
other lines come from `student_print`, `color_name` and the tagged union,
and are taken apart in the sections that follow.

#### Initializers: Positional, Designated and Compound Literals

An *initializer* gives an object its first value as part of its
definition. For a struct, the classic form lists values in member order:

```c
Point origin = { 0.0, 0.0 };
Student alice = { "Alice", 1001, 3.85 };
```

This *positional* form is compact but fragile: if someone later inserts a
member between `id` and `gpa`, every initializer silently shifts. C99
added *designated initializers*, which name the member being set:

```c
Student carol = { .name = "Carol", .id = 1003 };
```

Designators may appear in any order, and members that are not mentioned
are not left as garbage. C11 §6.7.9p19 says that all subobjects not
initialized explicitly "shall be initialized implicitly the same as
objects that have static storage duration": integers become 0, floating
values 0.0, pointers the null pointer, and arrays are filled with zeros
element by element (§6.7.9p10). So `carol.gpa` is 0.0, and the 27 bytes of
`carol.name` after `"Carol"` are all `'\0'`. This is also why the idiom
`Student s = {0};` zeroes a whole struct: the first member gets an
explicit 0 and everything else is zeroed implicitly.

The rule applies only when there *is* an initializer. A local
`Student bob;` without one has an *indeterminate* value, whatever bytes
were on the stack, and reading a member before writing it is a bug.

A *compound literal* (C11 §6.5.2.5), `(type){ initializers }`, is an unnamed
object written inline: a struct value you can pass without inventing a
variable for it.

**Example 6.2** (Designated initializers fill the rest with zeros). The
program defines a `Config` struct with five members and initializes only
two, in reverse order:

```c
typedef struct {
    const char *name;
    int port;
    int timeout_ms;
    bool verbose;
    double ratio;
} Config;

Config cfg = { .port = 8080, .name = "server" };
Student carol = { .name = "Carol", .id = 1003 };
double d = point_distance((Point){ .y = 4.0, .x = 3.0 }, (Point){ 0 });
```

```text
--- Example 6.2: Designated initializers fill the rest with zeros
name server  port 8080  timeout_ms 0  verbose 0  ratio 0.0
carol: name "Carol", 27 trailing zero bytes in name[32], gpa 0.00
compound literals: distance = 5.0
```

The omitted members are zero, and the 32-byte name holds 32 − 5 = 27
zero bytes after `"Carol"`. The compound literal with backward
designators is the point (3, 4), and `(Point){ 0 }` is the origin.

#### Exercises

**Exercise 6.1.** A student writes

```c
struct point { double x, y; };
point p = { 1.0, 2.0 };
```

and the compiler rejects the second line. Explain why, and give two
different fixes.

<details><summary>Answer</summary>

The tag `point` is in the tag name space, so `point` alone is not a
type name (C11 §6.2.3p1). Either write `struct point p = { 1.0, 2.0 };`, or
add `typedef struct point point;`, after which `point p` is valid; a tag
and a typedef may share a name because they live in different name
spaces.

</details>

**Exercise 6.2.** Predict the values of all five members of
`Config c = { .port = 80, 5000 };` using the `Config` of Example 6.2.

<details><summary>Answer</summary>

After a designator, a positional initializer continues with the *next*
member (C11 §6.7.9p17). So `port` is 80, `timeout_ms` is 5000, and `name`
(a null pointer), `verbose` (false) and `ratio` (0.0) are zero-initialized.
The program checks this. Mixing the styles is legal but hard to read.

</details>

**Exercise 6.3.** Write `Point point_add(Point a, Point b)` and use
compound literals to compute the distance between (1, 2) and (4, 6) in a
single expression, without declaring any `Point` variables.

<details><summary>Answer</summary>

```c
static Point point_add(Point a, Point b)
{
    return (Point){ a.x + b.x, a.y + b.y };
}

double d = point_distance((Point){ 1, 2 }, (Point){ 4, 6 });   /* 5.0 */
```

The differences are 3 and 4, so the distance is exactly 5; the program
checks it. `point_add` returns a compound literal, which is copied into
the caller's result.

</details>

### 6.1.2 Accessing Members: Dot and Arrow

C has one member operator for a struct you have and one for a struct
you point to; the most common bugs involve string members.

#### The Dot and the Arrow

The *member-access operator* `.` (C11 §6.5.2.3p3) takes a struct on its left
and a member name on its right: `alice.id`. Because functions usually
receive structs through pointers (copying a large struct costs time, as
[§6.1.3](06-structs-enums-unions.md#613-structs-as-values) shows), C has a second operator. If `s` is a pointer to a struct,
`s->id` means `(*s).id` (§6.5.2.3p4). The parentheses matter: `.` binds
more tightly than unary `*`, so `*s.id` parses as `*(s.id)`, which is
nonsense for a pointer `s` and is rejected by the compiler.

In the street-address picture of
[§5.1.1](05-pointers.md#511-objects-addresses-and-the-address-of-operator),
`s` is the address of a house and `s->id` means "go there and open the drawer labelled `id`".
The compiler adds the member's fixed *offset* to the address and loads:
`id` is 32 bytes into a `Student`, so `s->id` is a 4-byte load from
`s + 32` ([§6.2](06-structs-enums-unions.md#62-layout-alignment-offsets-and-padding) derives the offsets).

The course's `student_print` uses the arrow and takes a pointer to
`const`, which promises not to modify the record:

```c
static void student_print(const Student *s)
{
    printf("Student { name: %-8s id: %d, gpa: %.2f }\n", s->name, s->id, s->gpa);
}
```

With the pointer arithmetic of
[§5.2.1](05-pointers.md#521-arithmetic-scales-by-the-pointed-to-type),
`(roster + 1)->id` is `roster[1].id`; the address moves by
`sizeof(Student)` = 48 bytes.

**Example 6.3** (Dot, arrow and pointers to array elements). A roster of
three students is modified through a pointer:

```c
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
```

```text
--- Example 6.3: Dot, arrow and pointers to array elements
sp->id = 1001, (*sp).id = 1001
Student { name: Alice    id: 1001, gpa: 3.90 }
Student { name: Bob      id: 2002, gpa: 3.42 }
Student { name: Dana     id: 1004, gpa: 3.97 }
```

The writes through `sp` and `sp + 1` change the array itself: a pointer
is the address of the original, not a copy.

#### Strings and Arrays Inside Structs

`char name[32]` stores the characters *inside* the struct, unlike a
`const char *name` member, which would store an 8-byte address of
characters kept elsewhere. Each `Student` is then self-contained, at the
price of a maximum of 31 characters plus the terminating `'\0'`.

An array is not a *modifiable lvalue* (C11 §6.3.2.1p1), so
`bob.name = "Bob";` does not compile. The course's demo copies the
string instead:

```c
Student bob;
strcpy(bob.name, "Bob");        /* strings inside structs need strcpy */
bob.id = 1002;
bob.gpa = 3.42;
```

`strcpy` is safe here only because `"Bob"` is a literal known to fit. With
a name of unknown length, such as one read from a file or the keyboard,
`strcpy` writes past the end of `name` into `id` and `gpa` and possibly
beyond the struct: a buffer overflow. The safe replacement of
[§3.3.2](03-arrays-strings.md#332-copying-concatenating-and-comparing),
`snprintf`, never writes more than the size it is given, always
terminates, and returns the length the full string *would* have had
(C11 §7.21.6.5), which detects truncation.

| Call | Writes at most | Terminates? | Detects truncation? |
| --- | --- | --- | --- |
| `strcpy(dst, src)` | `strlen(src) + 1` bytes | yes | no; overflows instead |
| `strncpy(dst, src, n)` | `n` bytes | not if `src` is long | no |
| `snprintf(dst, n, "%s", src)` | `n` bytes | yes, if `n > 0` | yes: return value ≥ `n` |

**Example 6.4** (Filling a fixed-size name safely). A 38-character name
is stored into `name[32]`, and the roster of Example 6.3 is searched for
the best grade point average:

```c
int want = snprintf(max.name, sizeof max.name, "%s", longname);

const Student *best = &roster[0];
for (size_t k = 1; k < ARRAY_LEN(roster); k++)
    if (roster[k].gpa > best->gpa) best = &roster[k];
```

```text
--- Example 6.4: Filling a fixed-size name safely
wanted 38 chars, stored 31: "Maximilian Alexander Feathersto"  (truncated)
best gpa: Student { name: Dana     id: 1004, gpa: 3.97 }
```

`snprintf` stored 31 characters and the terminator, and its return
value of 38 tells the caller that information was lost; `strcpy` would
have corrupted memory. When GCC can see both the literal and the buffer,
`-Wformat-truncation` (in `-Wall`) even warns at compile time. The search
keeps a pointer to the best element, so no `Student` is copied.

#### Exercises

**Exercise 6.4.** For `Student *s`, which of `s->gpa`, `(*s).gpa`,
`*s.gpa` and `s[0].gpa` are valid, and which are equal?

<details><summary>Answer</summary>

`s->gpa`, `(*s).gpa` and `s[0].gpa` are valid and identical: `s[0]` is
`*(s + 0)`, which is `*s`. `*s.gpa` parses as `*(s.gpa)` because postfix
`.` binds more tightly than unary `*`; `s.gpa` is a constraint violation
since `s` is a pointer, so the compiler rejects it.

</details>

**Exercise 6.5.** Find the bug and fix it:

```c
Student s;
s.name = "Eve";
s.id = 1006;
```

<details><summary>Answer</summary>

Arrays are not modifiable lvalues, so the assignment does not compile.
Copy the characters with `snprintf(s.name, sizeof s.name, "%s", "Eve");`,
or initialize the whole struct, `Student s = { .name = "Eve", .id = 1006 };`,
which also zeroes the otherwise indeterminate `gpa`.

</details>

**Exercise 6.6.** What does
`snprintf(buf, 32, "%s", "0123456789012345678901234567890123456789")`
return, and what is `strlen(buf)` afterwards?

<details><summary>Answer</summary>

The source has 40 characters. `snprintf` returns 40, the length it would
have written with unlimited space, and stores 31 characters plus the
terminator, so `strlen(buf)` is 31. The program checks both numbers. A
return value ≥ the buffer size is the signal of truncation.

</details>

### 6.1.3 Structs as Values

Unlike arrays, structs can be assigned, passed and returned. This
section shows what each operation copies, and why `==` is missing.

#### Assignment and Shallow Copies

Assigning one struct to another, `b = a;`, copies every member
(C11 §6.5.16.1), including array members: assigning a `Student` copies all 32
characters of `name`. The struct is an envelope that lets an array move
as a unit.

The copy is *shallow*, like Python's `copy.copy`: a pointer member is
copied as an address, as a copied address book lists the same houses.
Who *owns* the house, and must free it, is the question of [Chapter 7](07-dynamic-memory.md); a
struct with an owning pointer must not be copied casually, or two owners
will free the same block.

**Example 6.5** (Assignment copies arrays, not what pointers point to).
A `Student` and a `Tag` struct, whose `label` member points to a local
buffer, are both copied and then modified through the copy:

```c
typedef struct {
    char *label;     /* points to storage owned by someone else */
    int count;
} Tag;

Student a = { "Alice", 1001, 3.85 };
Student b = a;                       /* copies the whole name array */
strcpy(b.name, "Alicia");

char buf[16] = "red";
Tag t1 = { buf, 1 };
Tag t2 = t1;                         /* shallow: both labels point at buf */
strcpy(t2.label, "blue");
t2.count = 2;
```

```text
--- Example 6.5: Assignment copies arrays, not what pointers point to
a.name = Alice, b.name = Alicia
t1 = { blue, 1 }, t2 = { blue, 2 }, same label pointer: yes
```

The array was copied, so `a.name` is unchanged; both labels hold the
address of `buf`, so the write through `t2.label` shows in `t1`.

#### Passing and Returning Structs

C passes every argument *by value*
([§2.1.2](02-functions.md#212-pass-by-value)), so a struct argument is
copied whole and changes inside the function never reach the caller. To
modify a struct, or to avoid copying a large one, pass a pointer:
`point_distance` takes small `Point`s by value, `student_print` takes a
`const Student *`.

The cost depends on the *calling convention*, here the System V AMD64
ABI of [§2.3.1](02-functions.md#231-the-system-v-amd64-calling-convention),
which classifies aggregates in 8-byte *eightbytes*:

- A struct of at most 16 bytes travels in registers. `Point` is two
  `double`s, both of class SSE, so the first `Point` argument goes in
  registers `xmm0` and `xmm1`, the second in `xmm2` and `xmm3`, and a
  returned `Point` comes back in `xmm0` and `xmm1`. Passing a `Point` by
  value is as cheap as passing two `double`s.
- A struct larger than 16 bytes has class MEMORY. A `Student` argument is
  copied onto the stack, all 48 bytes. A returned `Student` is written by
  the callee into space the caller provides; the caller passes the address
  of that space as a hidden first argument in `rdi`, and the callee returns
  the same address in `rax`.

GCC 13 at `-O2` compiles `int sid(Student s) { return s.id; }` to one
load, `mov eax, DWORD PTR 40[rsp]`: the copy begins 8 bytes above the
return address, and `id` is 32 bytes into it. Large structs should be
passed as `const T *`, one register whatever the size.

**Example 6.6** (By value, by pointer, and returning a struct). Two
functions try to raise a grade point average by 0.10, and a third
returns a new `Point`:

```c
static void raise_gpa_copy(Student s) { s.gpa += 0.10; }
static void raise_gpa(Student *s)     { s->gpa += 0.10; }

static Point midpoint(Point a, Point b)
{
    return (Point){ (a.x + b.x) / 2, (a.y + b.y) / 2 };
}
```

```text
--- Example 6.6: By value, by pointer, and returning a struct
after raise_gpa_copy: 3.42
after raise_gpa:      3.52
midpoint = (1.5, 2.0); sizeof(Point) = 16, sizeof(Student) = 48
```

Only the pointer version changed `bob`; the other modified a copy that
vanished on return. The sizes 16 and 48 sit on either side of the
16-byte register limit.

#### Comparing Structs

C has no `==` for structs (C11 §6.5.9p2 allows only arithmetic types and
pointers), because there is no single right answer. Two `Student`s with
the same name *string* may hold different bytes after the `'\0'`; two `double` members may be
`0.0` and `-0.0` (equal as numbers, different as bits) or both NaN (equal
as bits, unequal as numbers); and the padding bytes the compiler inserts
([§6.2](06-structs-enums-unions.md#62-layout-alignment-offsets-and-padding)) have unspecified values (§6.2.6.1p6). A byte-wise comparison with
`memcmp(&a, &b, sizeof a)` looks tempting and is wrong for all three
reasons.

The correct approach compares each member by its meaning: `strcmp` for
strings, `==` for integers, an exact or tolerant test for floating point,
just as a Python `dataclass` generates `__eq__` member by member.

**Example 6.7** (Comparing structs member by member). Two students both
named `"Bob"` are built, one from a zeroed name array and one from a name
array filled with `'x'`:

```c
static bool student_equal(const Student *a, const Student *b)
{
    return strcmp(a->name, b->name) == 0 && a->id == b->id && a->gpa == b->gpa;
}
```

```text
--- Example 6.7: Comparing structs member by member
student_equal: equal; memcmp of the name arrays: different
s1.name[4] = 0, s2.name[4] = 'x'
```

A byte comparison of the arrays sees the leftover `'x'` characters after
the terminator; `memcmp` on whole structs would also compare the padding
bytes, which the program never controls.

#### Exercises

**Exercise 6.7.** Predict the output:

```c
char a[8] = "cat", b[8] = "dog";
Tag x = { a, 1 }, y = x;
y.label = b;
y.label[0] = 'h';
printf("%s %s\n", x.label, y.label);
```

<details><summary>Answer</summary>

`cat hog`. After `y = x` both labels point to `a`, but `y.label = b`
redirects only `y`'s pointer. The write `y.label[0] = 'h'` then changes
`b` to `"hog"`; `x.label` still points to the untouched `"cat"`. Changing a
pointer member and changing what it points to are different operations.

</details>

**Exercise 6.8.** Under the System V AMD64 ABI, where are the arguments of
`point_distance(origin, p)` passed? How many bytes are copied when a
function `void f(Student s)` is called?

<details><summary>Answer</summary>

Each `Point` is 16 bytes of class SSE, so `origin` goes in `xmm0`/`xmm1`
and `p` in `xmm2`/`xmm3`; the `double` result returns in `xmm0`. A
`Student` is 48 bytes, more than 16, so it is class MEMORY and all 48
bytes are copied onto the stack for every call. Passing `const Student *`
copies 8 bytes in a register instead.

</details>

**Exercise 6.9.** A programmer writes `bool same = memcmp(&a, &b, sizeof a)
== 0;` for two `Student`s built with `strcpy` and member assignments. Give
three reasons this may report "different" for students you would consider
equal, and one reason it may report "equal" for values you would consider
different.

<details><summary>Answer</summary>

"Different": (1) bytes after the name's `'\0'` may differ (Example 6.7);
(2) the padding bytes 36..39 are unspecified; (3) `gpa` may be `0.0` and
`-0.0`. "Equal": two identical NaN bit patterns, although
`NaN == NaN` is false.

</details>

### 6.1.4 Self-Referential and Flexible Structs

Two special forms of struct underlie the next chapters: a struct that
points to its own type, and one whose last member has a run-time size.

#### Self-Reference and Incomplete Types

A struct type is *incomplete* from its tag's first appearance until the
closing brace of its definition (C11 §6.7.2.3p4). An incomplete type has no
known size, so you cannot declare an object of it, but you *can* declare
a pointer to it, because every pointer to a struct has the same size and
representation (§6.2.5p28). That is exactly what a linked-list node
needs:

```c
struct Node {
    int value;
    struct Node *next;     /* pointer to an incomplete type: fine */
};
```

A member `struct Node next;` without the `*` is rejected (C11 §6.7.2.1p3): a
node containing a node would have infinite size. The pointer refers to
the next carriage of the train rather than containing it.

Incomplete types also give C its best tool for hiding data, the *opaque
type*. A header declares only `typedef struct Stack Stack;` together with
functions such as `Stack *stack_new(void)` and `void stack_push(Stack *,
int)`. Users of the header can hold and pass `Stack *` pointers but cannot
see or touch the members, and cannot even take `sizeof(Stack)`; only the
`.c` file that implements the functions defines `struct Stack { ... }`.
Programs treat `FILE` from `<stdio.h>` this way, holding only `FILE *`,
and [Chapter 12](12-advanced-topics.md) builds interfaces on the same idea.

**Example 6.8** (A chain of self-referential nodes). Three nodes on the
stack are linked and walked:

```c
struct Node n3 = { 30, NULL };
struct Node n2 = { 20, &n3 };
struct Node n1 = { 10, &n2 };
for (const struct Node *p = &n1; p != NULL; p = p->next) { ... }
```

```text
--- Example 6.8: A chain of self-referential nodes
10 -> 20 -> 30
3 nodes, sum 60; sizeof(struct Node) = 16
```

The null pointer marks the end of the list. A node is 16 bytes, not 12:
padding puts the pointer at offset 8, a multiple of its alignment ([§6.2](06-structs-enums-unions.md#62-layout-alignment-offsets-and-padding)).
[Chapter 8](08-data-structures.md) builds lists and trees from such nodes.

#### Flexible Array Members

Sometimes a record has a header and a variable number of elements: a
network packet with its payload, a polynomial with its coefficients, a
signal with its samples. C99 made this pattern official with the
*flexible array member* (C11 §6.7.2.1p18): the last member of a struct with
at least one other member may be an array with no size.

```c
typedef struct {
    size_t len;
    double data[];   /* flexible array member */
} Samples;

Samples *s = malloc(sizeof(Samples) + n * sizeof(double));
```

`sizeof(Samples)` counts only the fixed part, and one block holds the
header and `n` elements, so `s->data[k]` is valid for `0 ≤ k < n`.
Compared with a `double *data` member, this saves an allocation and a
`free` and keeps the elements next to the header in the cache. Such a
struct cannot be an array element or a member of another struct. The
pre-C99 "struct hack", `double data[1]` indexed past its end, is
undefined behaviour.

**Example 6.9** (A flexible array member). Five samples `k²` are stored
and summed:

```text
--- Example 6.9: A flexible array member
sizeof(Samples) = 8, offsetof data = 8, malloc(48) for 5 samples, sum 30
```

The allocation is 8 + 5 × 8 = 48 bytes, and 0 + 1 + 4 + 9 + 16 = 30.
The block is freed, as LeakSanitizer verifies.

#### Exercises

**Exercise 6.10.** Why does `struct Node { int v; struct Node next; };`
fail to compile, while `struct Node { int v; struct Node *next; };`
succeeds?

<details><summary>Answer</summary>

Inside its own definition `struct Node` is incomplete (C11 §6.7.2.3p4), and a
member may not have incomplete type (§6.7.2.1p3). Even in principle, the
size would satisfy `size = 4 + size`, which has no finite solution. A
pointer to an incomplete type is a complete type of known size (8 bytes
on LP64), so the second version is fine.

</details>

**Exercise 6.11.** How many bytes should be allocated for a `Samples`
holding 10 values? Write the allocation so that it cannot be wrong if
the element type later changes to `float`.

<details><summary>Answer</summary>

`sizeof(Samples) + 10 * sizeof(double)` = 8 + 80 = 88 bytes (checked by
the program). Robust form: `malloc(sizeof *s + n * sizeof s->data[0])`.
`sizeof` does not evaluate its operand, so using `s` before it is
assigned is fine. [Chapter 7](07-dynamic-memory.md) adds the check that `n * sizeof s->data[0]`
cannot overflow.

</details>

**Exercise 6.12.** Write the header for an opaque `Counter` type with
functions to create, increment, read and destroy a counter. Why can a user
of the header not write `Counter c;`?

<details><summary>Answer</summary>

```c
typedef struct Counter Counter;      /* incomplete here */
Counter *counter_new(void);
void counter_inc(Counter *c);
long counter_get(const Counter *c);
void counter_free(Counter *c);
```

`Counter c;` needs the size of `struct Counter`, which only the
implementation file knows, so users can only hold pointers.

</details>

## 6.2 Layout: Alignment, Offsets and Padding

Between members, and after the last one, the compiler may leave unused
*padding* bytes. This sub chapter explains why, states the rules, and
shows how to design and verify a layout.

### 6.2.1 Alignment

Every object type has an *alignment*: objects of the type must start at
an address that is a multiple of it.

#### What Alignment Is

C11 §6.2.8p1 defines an alignment as "an implementation-defined integer
value representing the number of bytes between successive addresses at
which a given object can be allocated", and requires it to be a power of
two (§6.2.8p4). The operator `_Alignof(type)` (§6.5.3.4) gives it, just as
`sizeof` gives the size. On the book's platform the scalar types are
*naturally aligned*: a 4-byte `int` lives at a multiple of 4, an 8-byte
`double` or pointer at a multiple of 8.

Picture a car park with bays painted every 4 metres for cars and every
8 metres for lorries: alignment says on which painted lines a type may
park.

The type `max_align_t` from `<stddef.h>` (C11 §7.19p2) has the largest
*fundamental alignment*, the strictest alignment any ordinary type
needs. On x86-64 that is 16, because of `long double` (the 80-bit x87
format stored in 16 bytes). `malloc` must return memory suitably aligned
for any object with fundamental alignment (§7.22.3p1), so on this
platform every pointer from `malloc` is a multiple of 16. Types that need
more, such as 64-byte-aligned buffers for vector instructions, use
`aligned_alloc` (§7.22.3.1) or the `_Alignas` specifier (§6.7.5).

Misalignment is a matter of correctness in C: converting a pointer to a
type whose alignment it does not satisfy is undefined behaviour
(C11 §6.3.2.3p7), so `*(int *)(buf + 1)` on a byte buffer is a bug, and UBSan
reports the misaligned load.

**Example 6.10** (Sizes and alignments of the basic types). The program
prints `sizeof` and `_Alignof` for the basic types and checks that 100
`malloc` results are all 16-byte aligned:

```text
--- Example 6.10: Sizes and alignments of the basic types
type          size  align
char             1      1
short            2      2
int              4      4
long             8      8
float            4      4
double           8      8
long double     16     16
void *           8      8
max_align_t     32     16
malloc(1..100): 0 results not 16-byte aligned
```

Every alignment is a power of two. `max_align_t` is a struct of a
`long long` and a `long double` in GCC's `<stddef.h>`, hence 32 bytes.
These numbers are platform-specific (on 32-bit x86 Linux `double` has
alignment 4 in structs; on 64-bit Windows `long` is 4 bytes), so portable
code asks `sizeof` and `_Alignof`.

#### Why Hardware Wants It

Memory does not move between the processor and DRAM one byte at a time.
It moves in *cache lines*, 64 bytes on current x86 and most ARM cores,
and it is mapped by the operating system in *pages* of 4096 bytes. An
aligned load of 1, 2, 4, 8 or 16 bytes can never straddle a line or a
page boundary, because line and page sizes are multiples of the load
size. A misaligned load can: the hardware must then fetch two lines (and
in the worst case translate two pages), and splice the halves together.

x86 tolerates misalignment at a cost; some ARM cores, SPARC and older
RISC processors fault. Atomics are strictest: on x86 a locked instruction
that straddles a cache line (a "split lock") stalls the memory system and
can be made to trap by Linux. Natural alignment makes the same code fast
and correct everywhere.

**Example 6.11** (Which loads straddle a cache line). For loads of 2, 4, 8
and 16 bytes, the program tries every start offset within a 64-byte line
and counts how many reach into the next line, for all starts and for the
aligned starts only:

```text
--- Example 6.11: Which loads straddle a cache line
load size  straddling starts in a 64-byte line  aligned starts that straddle
        2                                       1                             0
        4                                       3                             0
        8                                       7                             0
       16                                      15                             0
```

A load of `s` bytes straddles when it starts in the last `s − 1` bytes
of a line. None of those starts is a multiple of `s`, because 64 is: an
aligned load always ends inside its line.

#### Exercises

**Exercise 6.13.** What are `sizeof` and `_Alignof` of
`struct { char c; short s; }` on the book's platform, and at what offset
is `s`?

<details><summary>Answer</summary>

`s` needs a multiple of 2, so it sits at offset 2 after one padding byte;
the struct's alignment is the larger of 1 and 2, namely 2; and the size is
4, already a multiple of 2. The program checks all three.

</details>

**Exercise 6.14.** In a 4096-byte page, how many of the 4096 possible
start addresses of a 16-byte load straddle a 64-byte cache line?

<details><summary>Answer</summary>

The page holds 64 lines, and in each line 15 starts straddle (the last
15 bytes), so 64 × 15 = 960. The program counts this directly by trying
all 4096 starts.

</details>

**Exercise 6.15.** Is the pointer returned by `malloc(sizeof(long
double))` correctly aligned for a `long double`? For an array of 4
`double`s used with 32-byte vector loads that require 32-byte alignment?

<details><summary>Answer</summary>

Yes for `long double`, whose alignment 16 is fundamental. Not
necessarily for 32 bytes, which exceeds it: use `aligned_alloc(32, size)`
with `size` a multiple of 32.

</details>

### 6.2.2 The Layout Rules

A struct's layout follows from three rules of C11 §6.7.2.1 and one
convention of the platform's ABI.

#### Offsets in Declaration Order

The rules are:

1. Members are placed at *increasing addresses in declaration order*
   (C11 §6.7.2.1p15); unlike Rust's, a C compiler may not reorder them.
2. There is no padding before the first member (§6.7.2.1p15): a pointer to
   the struct, suitably converted, points to its first member, which sits
   at offset 0.
3. Padding may follow any member, including the last (§6.7.2.1p15, p17).

The standard permits padding but does not say how much. The ABI does: on
the System V platforms, each member is placed at the next offset that is
a multiple of its alignment, the struct's alignment is the largest of its
members' alignments, and the struct's size is rounded up to a multiple of
that alignment. These are the rules every C compiler for x86-64 Linux
follows, so code compiled by GCC and Clang can share structs.

The algorithm is short enough to write down:

```c
size_t at = 0, align = 1;
for (each member m in declaration order) {
    at = round_up(at, m.align);     /* skip padding to the next aligned slot */
    offset[m] = at;
    at += m.size;
    align = max(align, m.align);
}
size = round_up(at, align);         /* trailing padding */
```

Think of a shelf with notches: a pamphlet followed by an encyclopedia
leaves a gap before the encyclopedia's notch.

**Example 6.12** (Layout by hand, checked against offsetof). The example
program implements exactly this algorithm and applies it to two structs
with the same three members in different orders. It prints the layout and
checks every offset and the total size against what GCC computed:

```text
--- Example 6.12: Layout by hand, checked against offsetof
struct { char a; double b; char c; }   a@0, pad 1..7, b@8, c@16, pad 17..23 -> 24 bytes
struct { double b; char a; char c; }   b@0, a@8, c@9, pad 10..15 -> 16 bytes
```

In the first order `b` is pushed from offset 1 to 8, and the size is
rounded from 17 up to 24: ten bytes of data cost 24. With the `double`
first, only six bytes of tail padding remain: a third less memory, purely
by reordering.

#### Tail Padding and Arrays of Structs

Why round the size up at the end, where no further member needs
alignment? Because of arrays. Array elements are contiguous, so element
`k` of an array of `T` sits at `k × sizeof(T)` bytes from the start (the
pointer arithmetic of [Chapter 5](05-pointers.md)). If `sizeof(struct { double d; char c; })`
were 9, the second element's `d` would sit at offset 9, misaligned. With
the size rounded up to 16, every element starts at a multiple of 16 and
every `d` is aligned. `sizeof` therefore includes the tail padding
(C11 §6.5.3.4p4), and so does every `malloc(n * sizeof(T))`.

The course's `Student` shows both kinds of padding at work. Its 32-byte
`name` ends at offset 32, a multiple of 4, so `id` follows directly. But
`id` ends at 36, which is not a multiple of 8, so four padding bytes
precede `gpa`. The struct's alignment is 8 (from `gpa`), and 48 is
already a multiple of 8, so there is no tail padding.

**Example 6.13** (The course's Student and TaggedValue). The program
prints the layouts of the course's two record types and a struct with
tail padding:

```text
--- Example 6.13: The course's Student and TaggedValue
Student: size 48, align 8; offsets name 0, id 32, gpa 40
padding between id and gpa: bytes 36..39 (4 bytes)
array stride: (char *)&roster[1] - (char *)&roster[0] = 48
TaggedValue: size 16, align 8; tag 4 bytes at 0, union 8 bytes at 8
struct { double d; char c; }: size 16 (7 bytes of tail padding)
```

The array stride equals `sizeof(Student)`. `TaggedValue` is a 4-byte
tag, four bytes of padding and an 8-byte union at offset 8. The program
checks each number against both the compiler and its own layout engine.

#### Exercises

**Exercise 6.16.** Give the offset of each member and the size of
`struct { char a; int b; char c; short d; }`.

<details><summary>Answer</summary>

`a` at 0; `b` needs a multiple of 4, so offset 4 (3 bytes of padding);
`c` at 8; `d` needs a multiple of 2, so offset 10 (1 byte of padding); the
data ends at 12, which is a multiple of the struct's alignment 4, so the
size is 12. The program checks all four offsets and the size.

</details>

**Exercise 6.17.** Why is `sizeof(struct { int a; char b; })` 8 rather
than 5? Give a concrete failure that would occur if it were 5.

<details><summary>Answer</summary>

The size must be a multiple of the alignment 4 so that array elements
stay aligned. With size 5, the second element's `a` would sit at offset
5: slow on x86, a fault elsewhere, and undefined behaviour in C.

</details>

**Exercise 6.18.** What are the size and alignment of
`struct { char c[3]; }` and of `struct { short s; char c; }`?

<details><summary>Answer</summary>

`struct { char c[3]; }` has alignment 1 (that of `char`) and size 3; no
padding is needed. `struct { short s; char c; }` has alignment 2 and size
4: the data ends at 3 and is rounded up to a multiple of 2. Both are
checked by the program.

</details>

### 6.2.3 Designing and Pinning Layouts

Since the compiler never reorders members, padding and layout stability
are the programmer's decisions.

#### Ordering Members to Remove Padding

The rule of thumb is to *sort members by decreasing alignment*. Each
member then starts where the previous one ended, at a multiple of its
alignment, so only tail padding can remain. The rule is sufficient, not
necessary: other orders can tie.

A million 24-byte records use 24 MB; reordered to 16 bytes, 16 MB, and
every loop moves a third less data through the caches.

**Example 6.14** (Searching all orders of a struct). The struct
`{ char tag; double v; short s; char flag; int n; }` has 16 bytes of data.
The program lays out all 5! = 120 orders of its members with the layout
engine of Example 6.12 and compares the declared order and the best order
with the compiler's `sizeof`:

```text
--- Example 6.14: Searching all orders of a struct
declared order { char tag; double v; short s; char flag; int n; }: 24 bytes
120 orders: smallest 16 bytes (reached by 16 orders), largest 32 bytes
sizeof(struct Mixed) = 24, sizeof(struct MixedBest) = 16
```

The decreasing-alignment order
`{ double v; int n; short s; char tag; char flag; }` reaches 16 bytes,
the data size. Sixteen of the 120 orders reach it, as a hand count
confirms: zero padding forces the `double` to offset 0 or 8,
and the other eight bytes can then be filled with the `int`, the `short`
and the two `char`s in 8 padding-free ways (the `int` first or last, and
in the remaining four bytes the `short` first or last with the two
`char`s in either order), giving 2 × 8 = 16. The worst orders need 32
bytes, twice the best; one of them is
`{ char tag; double v; char flag; int n; short s; }`, where each `char`
is followed by a member of larger alignment and the tail is rounded up
to 8.

#### offsetof, _Static_assert and Padding Leaks

Guessing a layout is error-prone, so C provides tools to ask and to
assert. The macro `offsetof(type, member)` from `<stddef.h>` (C11 §7.19p3)
gives a member's byte offset as a constant of type `size_t`. The static
assertion `_Static_assert(constant-expression, "message")` (§6.7.10)
fails the *compilation* if the expression is zero. Together they pin a
layout that crosses a boundary: a file format, a network packet, a
memory-mapped hardware register block, or a struct shared with assembly
code. The example program pins the two layouts this chapter relies on:

```c
_Static_assert(sizeof(Student) == 48, "Student is 48 bytes on LP64");
_Static_assert(offsetof(Student, id) == 32 && offsetof(Student, gpa) == 40,
               "Student member offsets");
_Static_assert(sizeof(TaggedValue) == 16 && offsetof(TaggedValue, as) == 8,
               "TaggedValue: 4-byte tag, 4 bytes padding, 8-byte union");
```

A changed member or a different ABI then stops the build instead of
silently reading old files at the wrong offsets.

Padding can also be a security hole. Padding bytes have unspecified
values (C11 §6.2.6.1p6), in practice stale memory such as old stack data, and
`fwrite(&s, sizeof s, 1, f)` or a socket send copies them out. The SEI
CERT C rule DCL39-C ("Avoid information leakage when passing a structure
across a trust boundary") exists because the Linux kernel has leaked
memory to user space this way. The defences are to zero the struct
before filling it (effective in practice, although the standard lets
member stores change padding), to remove the padding with explicit
members, or best to serialize member by member, as [Chapter 10](10-file-io.md) does.

**Example 6.15** (Counting padding bytes). For each struct of the chapter,
the program subtracts the sum of the member sizes from `sizeof`:

```text
--- Example 6.15: Counting padding bytes
struct       sizeof  members  padding
Student          48       44        4
TaggedValue      16       12        4
Padded           24       10       14
Reordered        16       10        6
Node             16       12        4
Mixed            24       16        8
```

`Padded` is more than half padding; `Student`'s four bytes are the bytes
36..39 of Example 6.13.

#### Exercises

**Exercise 6.19.** Reorder `struct { char tag; double v; short s; char
flag; int n; }` to minimize its size. What is the minimum, and is the
optimal order unique?

<details><summary>Answer</summary>

`{ double v; int n; short s; char tag; char flag; }` gives 8 + 4 + 2 + 1
+ 1 = 16 bytes, the data size, so nothing can be smaller. The order is
not unique: swapping the two `char`s gives another, and so does the
*increasing* order `{ char tag; char flag; short s; int n; double v; }`.
Example 6.14 finds 16 optimal orders among 120. (The course's THEORY.md
says "any order with decreasing alignment ties", which is true but
incomplete: non-decreasing orders reach 16 too.)

</details>

**Exercise 6.20.** Write static assertions that would catch a change to
`TaggedValue`'s size, to the offset of its union, or to the alignment of
the whole struct.

<details><summary>Answer</summary>

```c
_Static_assert(sizeof(TaggedValue) == 16, "size");
_Static_assert(offsetof(TaggedValue, as) == 8, "union offset");
_Static_assert(_Alignof(TaggedValue) == 8, "alignment");
```

All three hold on the book's platform; the program contains the first two
and checks the third.

</details>

**Exercise 6.21.** A server answers each request by filling a local
`Student s;` member by member and sending `send(fd, &s, sizeof s, 0)`.
Which bytes leak, and how would you fix the bug?

<details><summary>Answer</summary>

The 4 padding bytes 36..39, plus every byte of `name` after its
terminator, carry whatever was on the stack before. Fix it by
initializing `Student s = {0};` or `memset(&s, 0, sizeof s)` before
filling it, or better by serializing the members explicitly into a byte
buffer with a defined wire format ([Chapter 10](10-file-io.md)). The rule is CERT DCL39-C.

</details>

## 6.3 Enumerations

An enumeration names integer constants that belong together: colours,
kinds of value, states of a machine. It costs nothing at run time and
makes code easier to read and to check.

### 6.3.1 Named Integer Constants

An `enum` in C is a thin layer over `int`, and its traps come from how
thin it is.

#### Enumeration Constants Are ints

The declaration

```c
typedef enum {
    COLOR_RED,
    COLOR_GREEN,
    COLOR_BLUE
} Color;
```

does two things. It defines three *enumeration constants*, which
(C11 §6.7.2.2p3) have type `int` and the values 0, 1 and 2: the first
constant without an explicit value is 0, and each later one is the
previous value plus 1. And it defines an *enumerated type* `Color`, which
is "compatible with `char`, a signed integer type, or an unsigned integer
type", the choice being implementation-defined (§6.7.2.2p4). GCC picks
`unsigned int` when no constant is negative and `int` otherwise, so on the
book's platform a `Color` is 4 bytes and unsigned. The constants
themselves must fit in an `int` (§6.7.2.2p2); C23 relaxes this and also
lets a program fix the underlying type, as in `enum Color : unsigned char`.

C performs no checking: any `int` converts silently to `Color`, so
`Color c = 7;` compiles, and a `switch` must be ready for values outside
the list. Python's `enum.Enum` members, by contrast, are distinct objects
that cannot be confused with integers. A C enum is closer to a set of
`#define`s that the debugger knows (`gdb` prints `COLOR_GREEN`) and that
obey scope rules.

**Example 6.16** (Enumeration constants are ints). The program prints the
course's `Color` constants, an enumeration with explicit values, one with
mixed explicit and implicit values, and the sizes involved. It then asks
`color_name` about a value that is not a colour:

```c
enum HttpStatus { HTTP_OK = 200, HTTP_NOT_FOUND = 404, HTTP_TEAPOT = 418 };
enum Seq { A = 5, B, C = 2, D };
Color odd = (Color)7;
```

```text
--- Example 6.16: Enumeration constants are ints
COLOR_RED 0, COLOR_GREEN 1, COLOR_BLUE 2
HTTP_OK 200, HTTP_NOT_FOUND 404, HTTP_TEAPOT 418
A 5, B 6, C 2, D 3
sizeof(COLOR_GREEN) = 4, sizeof(Color) = 4
color_name((Color)7) = "unknown"
```

`C` restarts at 2 and `D` follows as 3; values need not be distinct or
ordered. `sizeof(Color)` is 4 here, but GCC's `-fshort-enums` would make
it 1. The course's `color_name` catches the stray 7 in its `default`:

```c
static const char *color_name(Color c)
{
    switch (c) {
    case COLOR_RED:   return "red";
    case COLOR_GREEN: return "green";
    case COLOR_BLUE:  return "blue";
    default:          return "unknown";
    }
}
```

#### Enums and Strings

C stores only the number, so printing an enumeration by name requires a
mapping. `color_name` uses a `switch`; an alternative is a *name table*
indexed by the enumeration, which designated array initializers
(C11 §6.7.9p6) make robust:

```c
typedef enum { SHAPE_CIRCLE, SHAPE_SQUARE, SHAPE_TRIANGLE, SHAPE_COUNT } Shape;

static const char *const SHAPE_NAMES[SHAPE_COUNT] = {
    [SHAPE_CIRCLE]   = "circle",
    [SHAPE_SQUARE]   = "square",
    [SHAPE_TRIANGLE] = "triangle",
};
```

The last constant, `SHAPE_COUNT`, is a *sentinel* equal to the number
of real constants; it sizes the table, bounds loops, and updates itself
when a constant is added. The designators tie each string to its
constant, so reordering the enumeration cannot misalign the table. The
reverse mapping is a loop that returns the sentinel for "not found".

A switch suits sparse values like 418 and gets compiler warnings
([§6.3.2](06-structs-enums-unions.md#632-enums-in-practice-switches-states-and-flags)); a table is data that can be searched and reused for parsing.

**Example 6.17** (A name table indexed by the enum). The program prints
the table and parses three names:

```text
--- Example 6.17: A name table indexed by the enum
0=circle 1=square 2=triangle 
shape_from_name("square") = 1
shape_from_name("triangle") = 2
shape_from_name("hexagon") = 3 (SHAPE_COUNT: not found)
```

The program also checks the name-to-constant round trip for every
shape.

#### Exercises

**Exercise 6.22.** Predict the values of `A`, `B`, `C` and `D` in
`enum { A = 5, B, C = 2, D };` and say whether two constants may share a
value.

<details><summary>Answer</summary>

5, 6, 2, 3: each constant without an `=` is one more than the previous
constant. Two constants may have the same value (for example
`enum { LOW = 0, OFF = 0 };`), which is legal and sometimes used for
aliases. Example 6.16 prints and checks these values.

</details>

**Exercise 6.23.** Does `Color c = 7;` compile? What does
`color_name(c)` return, and what would a `switch` without a `default`
branch do?

<details><summary>Answer</summary>

It compiles: an `int` converts implicitly to an enumerated type, and 7
is representable in GCC's underlying `unsigned int`. `color_name` returns
`"unknown"` from its `default` branch (Example 6.16). A switch without
`default` matches no case and does nothing, so a function that returns
from each case falls off the end; GCC's `-Wreturn-type` warns about that
path, and code after the switch should handle it.

</details>

**Exercise 6.24.** Write `bool color_from_name(const char *s, Color
*out)` that inverts the course's `color_name`.

<details><summary>Answer</summary>

```c
bool color_from_name(const char *s, Color *out)
{
    for (int k = COLOR_RED; k <= COLOR_BLUE; k++)
        if (strcmp(s, color_name((Color)k)) == 0) { *out = (Color)k; return true; }
    return false;
}
```

Reusing `color_name` keeps a single source of truth. The program checks
the round trip for all three colours. Adding a `COLOR_COUNT` sentinel to
`Color` would remove the hard-coded `COLOR_BLUE` bound.

</details>

### 6.3.2 Enums in Practice: Switches, States and Flags

Most enumerations drive a `switch` over a closed set of cases, or name
on/off flags combined in one integer.

#### Exhaustive Switches and State Machines

A *state machine* is always in one of a finite set of states and moves
between them by fixed rules: an enumeration names the states, a `switch`
(C11 §6.8.4.2) encodes the rules. The British traffic light is the textbook
case: red, red and amber, green, amber, red.

GCC's `-Wswitch` (in `-Wall`) warns when a `switch` on an enumerated
value has no `default` and omits a constant; `-Wswitch-enum` warns even
with a `default`. A `default` protects against stray values like the 7
of Example 6.16 but hides new constants from `-Wswitch`. A common
compromise: no `default`, every constant handled, and the fallback
*after* the switch, as in `light_next`.

**Example 6.18** (A traffic-light state machine). Each state knows its
successor and its duration.

```c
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
```

```text
--- Example 6.18: A traffic-light state machine
red (30 s) -> red+amber (2 s) -> green (25 s) -> amber (3 s) -> red
cycle length 60 s
```

The cycle lasts 30 + 2 + 25 + 3 = 60 seconds. None of the program's
switches has a `default`, so adding a state makes `-Wall` point at every
function that must learn about it.

#### Flags: Enum Bits and Bit-Fields

Some properties are any-of-many: a file may be readable *and* writable.
Such *flags* are bits of one unsigned integer, named by power-of-two
constants: `|` combines, `&` tests, `& ~` clears and `^` toggles
([Chapter 11](11-bit-manipulation.md) develops these fully).

```c
enum Perm { PERM_READ = 1u << 0, PERM_WRITE = 1u << 1, PERM_EXEC = 1u << 2 };
unsigned p = PERM_READ | PERM_WRITE;        /* 3 */
if (p & PERM_WRITE) { ... }                 /* test */
p &= ~(unsigned)PERM_WRITE;                 /* clear */
```

Note that the combined value 3 is not one of the enumeration's constants,
which is why flag sets are stored in an `unsigned` rather than in a
variable of type `enum Perm`.

C also offers a struct-based alternative, the *bit-field* (C11 §6.7.2.1p9 to
p11): a member declared with a width in bits, such as `unsigned read : 1;`.
Adjacent bit-fields are packed into one *storage unit*, so several flags
take the space of one `unsigned`. A bit-field of type `unsigned int` with
width `w` holds values 0 to 2ʷ − 1, and storing a larger value reduces it
modulo 2ʷ, the ordinary rule for conversion to an unsigned type
(§6.3.1.3p2). But their layout is largely implementation-defined
(§6.7.2.1p11): unit size, bit order, straddling. You cannot take a
bit-field's address. Use them for compact in-memory records, and masks
and shifts for file formats and hardware registers.

**Example 6.19** (Flags as enum bits and as bit-fields). The same three
permissions as an integer and as a struct of bit-fields, plus a 5-bit
field assigned the value 33:

```c
struct PermBits {
    unsigned read  : 1;
    unsigned write : 1;
    unsigned exec  : 1;
    unsigned level : 5;
};
```

```text
--- Example 6.19: Flags as enum bits and as bit-fields
READ|WRITE = 3 = rw-; can write: yes, can exec: no
clear WRITE -> 1 = r--
struct PermBits: sizeof 4; read 1 write 0 exec 1 level 1
```

READ|WRITE is 1 + 2 = 3. The four bit-fields share one 4-byte
`unsigned`, and the 5-bit `level` stores 33 as 33 mod 32 = 1, silently
unless GCC can see a constant.

#### Exercises

**Exercise 6.25.** Which GCC warning options report that `color_name`
lacks a case for a new constant `COLOR_ALPHA`? Which report it for
`tagged_value_print` after adding `VALUE_BOOL`?

<details><summary>Answer</summary>

`color_name` has a `default`, so only `-Wswitch-enum` reports it.
`tagged_value_print` has no `default`, so `-Wswitch` (enabled by `-Wall`)
reports it, and `-Wswitch-enum` does too. Both behaviours were confirmed
with GCC 13 on the book's platform.

</details>

**Exercise 6.26.** With the `Perm` flags, what is `PERM_READ | PERM_EXEC`?
What do you get by applying `^ PERM_WRITE` to it once, and twice?

<details><summary>Answer</summary>

1 + 4 = 5 (`r-x`). XOR toggles: once gives 7 (`rwx`), twice gives 5 again.
The program checks all three values.

</details>

**Exercise 6.27.** A bit-field `unsigned f : 3;` is assigned the value 9
from a variable. What does it hold? What would change if the field were
declared `int f : 3;`?

<details><summary>Answer</summary>

9 mod 8 = 1. Whether a plain `int` bit-field is signed is
implementation-defined (C11 §6.7.2p5); GCC makes it signed, range −4 to 3,
and the out-of-range 9 converts in an implementation-defined way
(§6.3.1.3p3), on GCC also to 1. The program checks both.

</details>

## 6.4 Unions, Type Punning and Strict Aliasing

A struct puts its members side by side; a union puts them on top of each
other. This sub chapter builds variant types from unions, then turns to
the rules for reading the same bytes as two types.

### 6.4.1 Unions

A union has the syntax of a struct, but every member starts at offset 0.

#### One Storage, Many Views

C11 §6.2.5p20 describes a union type as "an overlapping nonempty set of
member objects". Its size is large enough for its largest member
(§6.7.2.1p16), its alignment is the largest of its members' alignments,
and its size is rounded up to a multiple of that alignment, for the same
array reason as a struct. A pointer to the union, suitably converted,
points to each member.

A union is a shared whiteboard: big enough for the largest diagram, and
showing whatever the last group wrote, read in your own notation. Storing
one member changes the bytes of the others. Reading a member other than
the last one written is defined in C, *type punning*: footnote 95 (to
C11 §6.5.2.3p3) says the bytes are "reinterpreted as an object
representation in the new type". Two caveats apply. The reinterpreted bytes might not be a valid value of
the new type (a *trap representation*, which no integer or floating type
on x86-64 has), and bytes beyond the size of the member last
written take unspecified values (§6.2.6.1p7). The course's documentation
says "only the most recently written member is valid": a safe rule, but stricter than C, which defines the
reinterpretation (C++ does not).

**Example 6.20** (One storage, many views). A union of an `int`, a
`float` and four bytes is written through one member and read through
the others; then four unions are measured:

```c
union Number { int i; float f; unsigned char bytes[4]; } u;
u.i = 0x41424344;
u.f = 1.0f;
```

```text
--- Example 6.20: One storage, many views
u.i = 0x41424344 -> bytes 44 43 42 41
u.f = 1.0f  -> bytes 00 00 80 3f
sizeof: union Number 4, {char; double} 8, {char[5]; int} 8, {char[9]; double} 16
```

The bytes appear reversed because x86-64 is *little-endian*: the least
significant byte has the lowest address. `1.0f` is `0x3f800000`
([§6.4.3](06-structs-enums-unions.md#643-legal-type-punning)). Five `char`s round up to the `int` alignment, 8; nine round up
to 16.

Example 6.1 showed the same for the course's union: members of 4, 8 and
8 bytes give 8 bytes, "max of members".

#### Tagged Unions

A union does not remember which member was written last. The program
must, and the standard pattern stores that knowledge next to the union as
an enumeration called the *tag*. The result is a *tagged union*, also
called a *discriminated union*, *variant* or *sum type*. The course's
`TaggedValue` is one:

```c
typedef enum { VALUE_INT, VALUE_DOUBLE, VALUE_STRING } ValueTag;

typedef struct {
    ValueTag tag;
    union {
        int i;
        double d;
        const char *s;
    } as;
} TaggedValue;

static void tagged_value_print(const TaggedValue *v)
{
    switch (v->tag) {
    case VALUE_INT:    printf("int %d\n", v->as.i); break;
    case VALUE_DOUBLE: printf("double %.3f\n", v->as.d); break;
    case VALUE_STRING: printf("string \"%s\"\n", v->as.s); break;
    }
}
```

Rust's `enum` stores the tag automatically and C++ has `std::variant`;
in Python every object carries its type and `isinstance` is the tag. In
C the tag is kept by hand. Three habits keep it right: create values only
through *constructor functions* that set tag and member together, read
them only inside a `switch` on the tag, and leave out `default` so that
`-Wswitch` (or `-Wswitch-enum`, as THEORY.md recommends) reports every
switch that misses a new variant.

`v->as.d` reads "v as a double"; C11's *anonymous* unions
(C11 §6.7.2.1p13) would allow plain `v->d`.

**Example 6.21** (Tagged values built by constructor functions). Three
constructors return a `TaggedValue` by value, using designated
initializers that reach into the union:

```c
static TaggedValue tv_int(int i)            { return (TaggedValue){ .tag = VALUE_INT,    .as.i = i }; }
static TaggedValue tv_double(double d)      { return (TaggedValue){ .tag = VALUE_DOUBLE, .as.d = d }; }
static TaggedValue tv_string(const char *s) { return (TaggedValue){ .tag = VALUE_STRING, .as.s = s }; }
```

The program builds an array of four values, prints each with the course's
`tagged_value_print`, counts the tags and adds up the numeric members:

```text
--- Example 6.21: Tagged values built by constructor functions
vals[0] = int 42
vals[1] = double 3.500
vals[2] = string "hello"
vals[3] = int -7
2 ints, 1 doubles, 1 strings; numeric sum 38.5
```

The sum 42 + 3.5 − 7 = 38.5 reads the member the tag names. Each value
is 16 bytes, twice a `double`: the price of carrying the type at run
time.

#### Exercises

**Exercise 6.28.** Give `sizeof` of `union { char c[5]; int i; }` and of
`union { char c[9]; double d; }`, and explain each.

<details><summary>Answer</summary>

8 and 16. The largest members need 5 and 9 bytes, and the alignments are
4 and 8; rounding up to a multiple of the alignment gives 8 and 16, so
that arrays of the unions stay aligned. Example 6.20 prints and checks
both.

</details>

**Exercise 6.29.** A bug sets `v.tag = VALUE_INT; v.as.i = 42;` and later
reads `v.as.d`. Is the behaviour undefined? What does the program see?

<details><summary>Answer</summary>

Not undefined: reading another member is defined type punning
(footnote 95). But `as.i` wrote only 4 of the `double`'s 8 bytes; the
rest are unspecified (C11 §6.2.6.1p7), so the value is garbage. The bug is a
broken tag invariant, which reading through a `switch` on the tag
prevents.

</details>

**Exercise 6.30.** Add a `VALUE_BOOL` variant to `TaggedValue`. List every
change, and say which ones the compiler will remind you about.

<details><summary>Answer</summary>

Add the constant, a `bool b;` union member, a constructor `tv_bool`, and
a case in every switch on the tag; the size stays 16. `-Wswitch` reports
switches without `default`; others need `-Wswitch-enum`, and `if` chains
need review.

</details>

### 6.4.2 Effective Type and Strict Aliasing

Pointer casts look like a simpler way to view bytes as two types, and
are mostly forbidden. `restrict`
([§5.3.2](05-pointers.md#532-aliasing-and-the-restrict-qualifier)) is a
no-alias promise made by the programmer; strict aliasing is one made by
the types themselves.

#### The Rule of §6.5p7

Every object in C has an *effective type* (C11 §6.5p6). For a declared
variable it is the declared type. For memory from `malloc`, which has no
declared type, it is the type of the last non-character value stored
there, or the type copied in by `memcpy`. The *strict aliasing rule*
(§6.5p7) then lists the only lvalue types through which an object may be
accessed:

- a type compatible with the effective type, possibly qualified
  (`const`, `volatile`);
- the signed or unsigned variant of that type (an `int` may be accessed
  as `unsigned int`);
- an aggregate or union type that contains one of the above among its
  members;
- a **character type**: `char`, `signed char` or `unsigned char`.

Everything else is undefined behaviour. In particular a `float` object
may not be read through an `int *`, and an `int` may not be written
through a `float *`, even though both are 4 bytes. Two names for the same
memory are called *aliases*, and the rule says which aliases the compiler
must assume can exist. The optimizer turns it around: *an `int *` and a
`float *` never point to the same object*.

The character exception is what lets `memcpy`, `fwrite` and hex dumps
work: a character pointer to an object points to its lowest-addressed
byte, and increments reach the rest (C11 §6.3.2.3p7), so every object is
viewable as an array of `unsigned char`, its *object representation*
(§6.2.6.1p4). Any house may be inspected brick by brick, but you may not
walk into a bakery and order as if it were a pharmacy.

**Example 6.22** (An object's bytes, read through unsigned char). The
program views an `int` and a `double` as bytes:

```c
int x = 0x01020304;
const unsigned char *px = (const unsigned char *)&x;   /* always allowed */
```

```text
--- Example 6.22: An object's bytes, read through unsigned char
int 0x01020304 in memory: 04 03 02 01
double 1.0 in memory: 00 00 00 00 00 00 f0 3f
```

Each byte matches the shift `(x >> 8k) & 0xff`. The `double` 1.0 is
`0x3ff0000000000000`
([§1.2.3](01-fundamentals.md#123-floating-point-types)), most significant
bytes last.

#### What the Optimizer Assumes

Without the rule, every store through any pointer could change any
object, forcing reloads everywhere. Consider THEORY.md's function:

```c
int alias(int *i, float *f) { *i = 1; *f = 2.0f; return *i; }
```

If `i` and `f` could point to the same 4 bytes, the store to `*f` might
overwrite `*i`, and the function would have to reload it. Under strict
aliasing they cannot, so `*i` is still 1. GCC 13 at `-O2` on the book's
platform compiles it to

```asm
alias:
        mov     DWORD PTR [rdi], 1
        mov     eax, 1                   ; return value: the constant 1
        mov     DWORD PTR [rsi], 0x40000000
        ret
```

(omitting an `endbr64` instruction). The return value is the constant 1;
`0x40000000` is `2.0f`. Called as `alias((int *)&f, &f)`, it returns 1
although memory holds `0x40000000`. With `-fno-strict-aliasing` GCC
assumes any pointers may alias and emits

```asm
alias:
        mov     DWORD PTR [rdi], 1
        mov     DWORD PTR [rsi], 0x40000000
        mov     eax, DWORD PTR [rdi]     ; reload: *f may have changed *i
        ret
```

The Linux kernel builds with `-fno-strict-aliasing` for this reason;
ordinary programs should obey the rule. The example program runs only
defined cases: `alias` on distinct objects, and a variant with a
character pointer, which must reload because a character store may
modify any object:

```c
static int alias_char(int *i, unsigned char *c)
{
    *i = 1;
    *c = 2;
    return *i;
}
```

GCC compiles this one with the reload (`mov eax, DWORD PTR [rdi]`) even
at `-O2`.

**Example 6.23** (A character store forces a reload). Both functions are
called; `alias_char` receives two pointers to the same `int`:

```text
--- Example 6.23: A character store forces a reload
alias(&i, &f) on distinct objects returns 1
alias_char(&y, (unsigned char *)&y) returns 2; y = 2
```

The byte store hit the least significant byte of `y`, and the reload saw
it. The same function shape is right with `unsigned char *` and wrong
with `float *`. The sanitizers cannot detect aliasing violations, so the
safeguards are `-Wstrict-aliasing` (obvious cases only) and THEORY.md's
test: build the suite with `-O2` and with `-O2 -fno-strict-aliasing`,
and require identical results.

#### Exercises

**Exercise 6.31.** An object `int n` is accessed through lvalues of type
(a) `unsigned int`, (b) `const int`, (c) `float`, (d) `char`, (e) `volatile
unsigned int`, (f) `long`. Which accesses does C11 §6.5p7 allow?

<details><summary>Answer</summary>

Allowed: (a) the unsigned variant, (b) a qualified compatible type,
(d) a character type, and (e) a qualified version of the unsigned
variant.
Not allowed: (c) `float`, and (f) `long`, which is a different type even
where it has the same size as `int` (and on LP64 it is 8 bytes, so it
would also read past the object).

</details>

**Exercise 6.32.** On a big-endian machine, what do
`alias_char(&y, (unsigned char *)&y)` and `y` give for a 32-bit `int`?

<details><summary>Answer</summary>

The lowest-addressed byte is now the *most* significant, so after
`*i = 1` and `*c = 2` the bytes are `02 00 00 01`, and `y` =
`0x02000001` = 33554433. The function reloads and returns the same
value. The program computes this number with shifts.

</details>

**Exercise 6.33.** Explain why `char` may alias anything but `int8_t` is
not guaranteed to.

<details><summary>Answer</summary>

`int8_t` is a typedef (C11 §7.20.1.1) for an exact 8-bit two's complement
signed type. On GCC it is `signed char`, a character type, so it aliases
in practice; but an implementation could make it a distinct extended
integer type, which §6.5p7 would not cover. Use `unsigned char`.

</details>

### 6.4.3 Legal Type Punning

Decoding, hashing or serializing a value needs its bits. C has three
legal routes, all as fast as the illegal cast.

#### Three Legal Routes

1. **`memcpy`** into an object of the other type. `memcpy` copies bytes,
   so it is defined for any two objects of the same size, and it gives
   the destination the source's bit pattern. Compilers recognize a
   fixed-size `memcpy` and turn a 4-byte copy into a single register
   move; there is no function call in the optimized code.
2. **A union**, written through one member and read through another
   (C11 footnote 95; see [§6.4.1](06-structs-enums-unions.md#641-unions)). This is defined in C but not in C++, where the
   tool is `std::bit_cast` (C++20).
3. **Character access**: read the bytes through `unsigned char *` and
   assemble the value with shifts. This is the right way to read a value
   in a *specified* byte order from a file or a network packet, because
   it works the same on little- and big-endian machines.

The cast `*(uint32_t *)&f` breaks the aliasing rule, and on a byte
buffer the alignment rule too.

**Example 6.24** (The bits of a float, three legal ways). The program
reads the bits of `1.0f` by `memcpy`, by a union and by bytes, and then
decodes three floats into sign, exponent and fraction:

```c
static uint32_t float_bits(float x)
{
    uint32_t u;
    memcpy(&u, &x, sizeof u);
    return u;
}
```

```text
--- Example 6.24: The bits of a float, three legal ways
bits of 1.0f: memcpy 0x3f800000, union 0x3f800000, bytes 00 00 80 3f
        1 = 0x3f800000: sign 0, exponent 127 (2^0), fraction 0x000000 -> 1
     -2.5 = 0xc0200000: sign 1, exponent 128 (2^1), fraction 0x200000 -> -2.5
  0.15625 = 0x3e200000: sign 0, exponent 124 (2^-3), fraction 0x200000 -> 0.15625
```

An IEEE 754 binary32 number has 1 sign bit, 8 exponent bits with bias
127 and 23 fraction bits, and represents
`(−1)^sign × 1.fraction × 2^(exponent − 127)`. For −2.5 = −1.25 × 2¹ the
exponent field is 128 and the fraction 0.25 is `0x200000` = 2²¹ of 2²³.
The program rebuilds each value with `ldexp`.

#### The Fast Inverse Square Root, Done Right

The most famous type pun in history is the inverse square root from the
game Quake III Arena (source released in 2005). It computes `1/√x` from
the bits of `x`:

```c
float Q_rsqrt(float number)          /* the original, abridged: UB */
{
    long i;
    float x2 = number * 0.5F, y = number;
    i = *(long *)&y;                 /* evil floating point bit level hacking */
    i = 0x5f3759df - (i >> 1);
    y = *(float *)&i;
    return y * (1.5F - (x2 * y * y));
}
```

A float's bits, read as an integer `I`, approximate a scaled logarithm,
`I ≈ 2²³ (log₂ x + 127)`. Halving and negating it gives `log₂(1/√x)`, so
`magic − (I >> 1)` approximates the bits of `1/√x`, the constant
absorbing the bias and a correction. One step of Newton's method for
`f(y) = 1/y² − x`, which is `y ← y (3/2 − x y²/2)`, then roughly
squares the relative error: if `y = (1 + e)/√x`, the step gives
`(1 + e)(1 − e − e²/2) = 1 − 3e²/2 − e³/2` times `1/√x`.

The original code has two bugs by today's standards. `*(long *)&y`
violates strict aliasing. And it was written when `long` was 32 bits; on
LP64, `long` is 64 bits, so the cast reads 8 bytes from a 4-byte `float`,
four of them beyond the object. The repaired version uses `memcpy` and a
fixed-width `uint32_t`:

```c
static float q_rsqrt(float number)
{
    uint32_t i;
    float y = number;
    memcpy(&i, &y, sizeof i);                  /* NOT *(long *)&y */
    i = 0x5f3759dfu - (i >> 1);
    memcpy(&y, &i, sizeof y);
    return y * (1.5f - 0.5f * number * y * y); /* one Newton step */
}
```

GCC compiles both `memcpy` calls to register moves.

**Example 6.25** (The fast inverse square root, done right). The program
sweeps `v` from 0.01 to 1000 in steps of 1%, and records the largest
relative error `|q_rsqrt(v) √v − 1|` with and without the Newton step:

```text
--- Example 6.25: The fast inverse square root, done right
q_rsqrt(4) = 0.499154 (exact 0.5), q_rsqrt(2) = 0.706930 (exact 0.707107)
1158 samples in [0.01, 1000): max rel error 0.03432 before Newton, 0.00175 after one step
```

The bit trick alone is accurate to about 3.4%; one Newton step brings the
worst case to 0.175%, as the formula `3e²/2` predicts from
`e ≈ 0.034`, and which matches Lomont's (2003) analysis of the
constant, a maximum relative error of 0.00175228. Because Newton's method
converges quadratically, a second step would reduce it to about
`1.5 × 0.00175²`, a few times 10⁻⁶. Hardware now has a faster, more
accurate estimate (`rsqrtss`); the lasting lesson is how to write such code without undefined behaviour.

#### Exercises

**Exercise 6.34.** Write `uint32_t load_le32(const unsigned char *p)`,
which reads a little-endian 32-bit value from a byte buffer, without
undefined behaviour. What does `gcc -O2` make of it on x86-64?

<details><summary>Answer</summary>

```c
uint32_t load_le32(const unsigned char *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 |
           (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}
```

Character access is always allowed, the casts keep the shifts out of
the sign bit of a promoted `int`, and no alignment is assumed. GCC 13
compiles it to one instruction, `mov eax, DWORD PTR [rdi]`. On the bytes
`78 56 34 12` it returns `0x12345678`, as the program checks.

</details>

**Exercise 6.35.** Using the decoding of Example 6.24, give the bit
patterns of `-0.0f`, `2.0f` and `0.5f`.

<details><summary>Answer</summary>

`-0.0f` is sign 1 with all other bits 0: `0x80000000`. `2.0f` = 1 × 2¹:
exponent 128 = `0x80`, so `0x40000000` (the constant in the `alias`
assembly). `0.5f` = 1 × 2⁻¹: exponent 126 = `0x7e`, so `0x3f000000`. The
program checks all three with `float_bits`.

</details>

**Exercise 6.36.** Show that `q_rsqrt(4v)` is exactly `q_rsqrt(v)/2` for
normal floats away from the range limits, and conclude that the relative
error of Example 6.25 is periodic in `v` with period 4 (a factor of 4).

<details><summary>Answer</summary>

Multiplying by 4 adds 2 to the exponent field, so `I` grows by 2²⁴ and
`I >> 1` by exactly 2²³: the estimate's exponent drops by one, exactly
halving it. In the Newton step every product changes by an exact power of
two, and rounding commutes with such scaling, so the result is exactly
halved and the relative error repeats. The program checks the identity.

</details>

## Further reading

- ISO/IEC 9899:2011, *Information technology — Programming languages —
  C*, International Organization for Standardization, 2011.
- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- S. P. Harbison and G. L. Steele, *C: A Reference Manual*, 5th ed.,
  Prentice Hall, 2002.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat,
  2007.
- D. Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
- C. Lomont, *Fast Inverse Square Root*, Technical report, Purdue
  University, 2003.
- M. Matz, J. Hubička, A. Jaeger and M. Mitchell, *System V Application
  Binary Interface: AMD64 Architecture Processor Supplement*, 2013.
