# Chapter 4 — Matrices and Two-Dimensional Arrays

A matrix is the first data structure in this book with two coordinates.
Images are matrices of pixels, spreadsheets are matrices of cells, a
finite-difference simulation updates a matrix of grid values at every
time step, and the whole of linear algebra (rotations, least squares,
quantum mechanics) is matrix arithmetic. Python offers lists of lists
for this, and NumPy offers `ndarray`. C offers something simpler and
stricter: the two-dimensional array `int m[3][3]`, an array whose
elements are themselves arrays. That one sentence explains why the rows
lie end to end in memory, why a parameter must spell out the number of
columns, why `m + 1` jumps twelve bytes while `m[0] + 1` jumps four, and
why making the course's matrix functions `const`-correct draws a
warning before C23.

The course's Chapter 4 code is four short functions in `main.c`,
`matrix_print`, `matrix_add`, `matrix_multiply` and `matrix_transpose`,
all for 3×3 `int` matrices of size `MAT_N`. Around that core you will
learn how a 2-D array is laid out byte by byte (*row-major order*,
C11 §6.5.2.1p3), which uses of a flat index are formally undefined, how to
pass matrices whose size is known only at run time, how to test matrix
code so that a swapped index cannot hide, and why the loop order of a
matrix product can change its speed by orders of magnitude. The chapter closes with
the Pauli matrices of spin-½ from `<complex.h>`, whose algebra a program
can check with *exact* equality.

The chapter sits between arrays and pointers. It leans on [Chapter 3](03-arrays-strings.md#321-the-decay-rule)'s
rule of *array decay* (an array expression becomes a pointer to its
first element in most contexts) and applies it one level deeper, and it
prepares [Chapter 5](05-pointers.md#521-arithmetic-scales-by-the-pointed-to-type), where pointers to arrays such as `int (*)[3]` stop
being exotic. [Chapter 7](07-dynamic-memory.md#712-the-allocation-functions) returns to the heap allocations used here, and
[Chapter 8](08-data-structures.md#831-the-memory-hierarchy) measures the same cache effects with linked structures. Every
number below is printed and checked by the chapter's example program,
`book/examples/ch04.c`, which includes the course's `main.c` and runs
under AddressSanitizer and UBSan.

## 4.1 Arrays of Arrays

C has no separate matrix type. `int m[3][3]` nests the one-dimensional
arrays of [Chapter 3](03-arrays-strings.md): an array of three elements, each an array of three
`int`. This sub chapter shows how such an array is declared, where each
element lives in memory, and what the standard allows when an index
runs past the end of a row.

### 4.1.1 Declaring and Initializing a Two-Dimensional Array

The declaration describes nested boxes; the initializer mirrors it with
nested braces, and C fills whatever you leave out with zeros.

#### Rows, Columns and the Type `int[2][4]`

A *two-dimensional array* in C is an array whose element type is itself
an array type. The declaration

    int t[2][4];

declares `t` as "array of 2 elements, each of type `int[4]`". By
convention the first index is the *row* and the second is the *column*,
so `t` has 2 rows and 4 columns, and `t[r][c]` is the element in row `r`,
column `c`, both counted from zero. An array type "describes a
contiguously allocated nonempty set of objects with a particular member
object type" (C11 §6.2.5p20), and nothing forbids that member type from being
another array. The whole object has type `int[2][4]`, one row `t[0]` has
type `int[4]`, and one element `t[1][3]` has type `int`: each pair of
brackets peels off one layer.

An everyday picture is a block of flats. The building `t` has two
floors; each floor `t[r]` is a corridor of four doors; and behind each
door `t[r][c]` lives one `int`. To find a flat you name the floor first
and then the door. Python programmers will recognize the shape from a
list of lists, `t = [[1, 2, 3, 4], [5, 6, 7, 8]]`, but the resemblance
stops at the syntax. A Python list of lists is a list of *references* to
separate list objects, each allocated on its own, and the rows may even
have different lengths. A C 2-D array is one single object, with no
pointers inside it at all, in which every row has the same length.

**Example 4.1** (The shape of a two-dimensional array). The program
declares a 2×4 matrix and asks `sizeof` about each layer. The course's
`ARRAY_LEN(a)` divides `sizeof(a)` by `sizeof((a)[0])`, so on `t` it
counts rows and on `t[0]` columns:

```text
--- Example 4.1: The shape of a two-dimensional array
int t[2][4]:
      1   2   3   4
      5   6   7   8
sizeof t       = 32 bytes  (8 ints of 4 bytes)
sizeof t[0]    = 16 bytes  (one row of 4 ints)
sizeof t[0][0] =  4 bytes  (one int)
rows = ARRAY_LEN(t) = 2, cols = ARRAY_LEN(t[0]) = 4
```

The matrix occupies exactly `2 × 4 × 4 = 32` bytes: no header, no
length field, no padding between rows. (A 4-byte `int` is a fact of the
book's platform, x86-64 Linux with LP64; the standard requires only 16
bits.) In a function that receives the matrix as a parameter, the row
count is gone, as [§4.2.1](#421-fixed-size-parameters-the-courses-functions) explains.

#### Initializers: Braces, Elision and Zero Fill

An *initializer* gives an object its starting value in the declaration
itself. For a 2-D array the natural form uses one pair of braces per
row, as in the course's own `demo_matrices`:

```c
int a[MAT_N][MAT_N] = { {1, 2, 3}, {4, 5, 6}, {7, 8, 9} };
int identity[MAT_N][MAT_N] = { {1, 0, 0}, {0, 1, 0}, {0, 0, 1} };
```

Four further rules of C11 §6.7.9 cover everything else you will meet.

1. **Missing values are zero.** If a brace-enclosed list has fewer
   initializers than the aggregate has elements, the rest are
   initialized as objects with static storage duration would be, which
   for arithmetic types means zero (C11 §6.7.9p21). So `{ {1}, {2, 3} }`
   fills only three of twelve elements; the other nine are 0. The idiom
   `int m[3][4] = {0};` zeroes a whole matrix. A local array with *no*
   initializer at all, by contrast, holds indeterminate values, as the
   course's `int result[MAT_N][MAT_N];` does until a function writes it.
2. **Brace elision.** Inner braces may be left out. The initializers are
   then consumed in order, filling `t[0][0]`, `t[0][1]`, … across each
   row before the next (§6.7.9p20). This is legal but fragile, and GCC's
   `-Wmissing-braces` (part of `-Wall`) warns about it.
3. **Designated initializers** (C99). `[r][c] = value` names an element
   directly; elements not named are zero (§6.7.9p6, p17). This is the
   clearest way to write a sparse matrix.
4. **An unknown first dimension** is allowed in a declaration with an
   initializer, and the number of rows is taken from the initializer
   (§6.7.9p22). The second dimension can never be omitted, because the
   element type `int[]` would be incomplete (§6.7.6.2p1).

**Example 4.2** (Initializers: nested, flat, designated, inferred). Four
declarations exercise the four rules. The program prints each with the
chapter's helper `print_mat`, which takes any shape (it uses the
variable-length array parameters of [§4.3.1](#431-variable-length-array-parameters)):

```text
--- Example 4.2: Initializers: nested, flat, designated, inferred
int z[3][4] = { {1}, {2, 3} };
      1   0   0   0
      2   3   0   0
      0   0   0   0
int f[3][4] = { 1, 2, 3, 4, 5 };
      1   2   3   4
      5   0   0   0
      0   0   0   0
int d[3][4] = { [2][1] = 7, [0][3] = 9 };
      0   0   0   9
      0   0   0   0
      0   7   0   0
int u[][3] = { {1, 2, 3}, {4, 5, 6} };  -> 2 rows
```

Compare `z` and `f`. In `z` the inner braces end row 0 after a single
value, so the 2 starts row 1; in `f` the values 1 to 4 fill row 0 and 5
spills into row 1. One missing pair of braces silently shifts every
later value, which is why compilers warn about the flat form. The
designated form `d` places values by coordinates, in any order. The
program checks that the elements of `z`, `f` and `d` sum to 6, 15 and
16, so nothing else was set.

#### Exercises

**Exercise 4.1.** Predict `sizeof g`, `sizeof g[0]`, `sizeof g[0][0]`,
`ARRAY_LEN(g)` and `ARRAY_LEN(g[0])` for `double g[4][5];` on the book's
platform.

<details><summary>Answer</summary>

A `double` is 8 bytes, so one row of 5 is 40 bytes and the whole array
is 4 × 40 = 160 bytes. `sizeof g[0][0]` is 8, `ARRAY_LEN(g)` is
160/40 = 4 rows and `ARRAY_LEN(g[0])` is 40/8 = 5 columns.

</details>

**Exercise 4.2.** What does `int k[2][3] = { 1, 2, 3, 4 };` contain?
Rewrite it with full braces.

<details><summary>Answer</summary>

Brace elision fills row 0 with 1, 2, 3 and row 1 starts with 4; the rest
is zero, so `k` holds `{ {1, 2, 3}, {4, 0, 0} }`. The fully braced
spelling `{ {1, 2, 3}, {4} }` says the same without the
`-Wmissing-braces` warning.

</details>

**Exercise 4.3.** Why is `int bad[][] = { {1, 2}, {3, 4} };` an error,
while `int ok[][2] = { {1, 2}, {3, 4} };` is accepted?

<details><summary>Answer</summary>

The element type of `bad` would be `int[]`, an incomplete type, and
C11 §6.7.6.2p1 requires the element type of an array to be complete. The
compiler needs the size of one row to place the next one. In `ok` the
element type `int[2]` is complete and only the row count is inferred
from the initializer.

</details>

**Exercise 4.4.** How many rows does `int w[][4] = { [5][0] = 1 };`
have, and what is `sizeof w`?

<details><summary>Answer</summary>

The largest designated row index is 5, so the array has 6 rows
(C11 §6.7.9p22) and `sizeof w` is 6 × 4 × 4 = 96 bytes. All elements except
`w[5][0]` are zero.

</details>

### 4.1.2 Row-Major Layout

Memory is one-dimensional, a long street of numbered bytes, so a matrix
must be laid down in some order. C's order is fixed by the standard.

#### The Address Formula

Because `t` is an array of rows and an array stores its elements
contiguously, row 0 comes first in full, then row 1, then row 2. Within
a row the columns are contiguous too. The last index therefore varies
fastest as you walk through memory. This is *row-major order*, and the
standard states it as a consequence of the subscript rules: "It follows
from this that arrays are stored in row-major order (last subscript
varies fastest)" (C11 §6.5.2.1p3).

For `int m[R][C]` the byte offset of `m[r][c]` from the start of `m` is
therefore

    offset(r, c) = (r·C + c) · sizeof(int).

To reach row `r` you skip `r` whole rows of `C` elements each, and then
`c` more elements within the row. Notice which dimension appears in the
formula: the number of columns `C`, but never the number of rows `R`.
This single observation is why a function that takes a matrix must be
told the column count and may be left ignorant of the row count
([§4.2.1](#421-fixed-size-parameters-the-courses-functions)).

A theatre ticket is a good analogy. The seats are numbered row by row,
so seat `(r, c)` in a hall with `C` seats per row is the `(r·C + c)`-th
seat from the front-left corner. If the hall were renovated to have more
seats per row, every ticket number would change; adding rows at the back
would change none of them.

**Example 4.3** (Byte offsets of the course's matrix a). The program
takes the course's 3×3 matrix `a` and prints `(char *)&a[r][c] - (char
*)a` for all nine elements. Subtracting two `char *` pointers counts
bytes, because `sizeof(char)` is 1 by definition:

```text
--- Example 4.3: Byte offsets of the course's matrix a
offset of &a[r][c] from the start of a, in bytes:
         c=0  c=1  c=2
  r=0    0    4    8
  r=1   12   16   20
  r=2   24   28   32
(r*3 + c)*sizeof(int) matches all 9 offsets: yes
```

Read row by row, the offsets are consecutive multiples of 4 with no
gaps: row 1 begins 4 bytes after `a[0][2]`, where row 0 ends.

#### Strides: What `a + 1` and `a[0] + 1` Mean

The *stride* of a pointer is the distance its value moves when you add
1 to it. Pointer arithmetic scales by the size of the pointed-to type
(C11 §6.5.6p8), so the stride depends on the type, and the three
expressions `a`, `a[0]` and `&a` have three different types even though
they hold the same address.

- `a` has type `int[3][3]`. In an expression it decays (C11 §6.3.2.1p3) to
  a pointer to its first element, and its first element is a row, so
  `a` becomes `int (*)[3]`, "pointer to array of 3 `int`". Adding 1
  moves one row: 12 bytes.
- `a[0]` has type `int[3]` and decays to `int *`. Adding 1 moves one
  `int`: 4 bytes.
- `&a` is the address of the whole matrix, type `int (*)[3][3]`: the
  operand of `&` is one of the exceptions to decay in §6.3.2.1p3.
  Adding 1 moves past the entire matrix: 36 bytes.

The subscript operator ties these together. `E1[E2]` is defined as
`*((E1) + (E2))` (C11 §6.5.2.1p2), so `a[2][1]` is `*(*(a + 2) + 1)`: `a + 2`
steps two rows, `*` turns the row pointer into the row (which decays
again, to `int *` pointing at `a[2][0]`), `+ 1` steps one `int`, and the
final `*` reads it. Two dereferences for two dimensions; each step is
sized by the type it acts on.

**Example 4.4** (Strides: a + 1, a[0] + 1 and &a + 1). A `_Generic`
selection, the C11 type switch [Chapter 1](01-fundamentals.md#121-the-integer-types) used to print type names,
reports each expression's type:

```text
--- Example 4.4: Strides: a + 1, a[0] + 1 and &a + 1
expression  type            step in bytes
a + 1       int (*)[3]      12
a[0] + 1    int *            4
&a + 1      int (*)[3][3]   36
a, *a, a[0], &a[0][0] all hold the same address: yes
*(*(a + 2) + 1) = 8 = a[2][1]
```

Think of three rulers laid against the same starting point, marked in
matrices, rows and elements. The zero mark is shared, but the first tick
of each lands in a different place. This is the two-dimensional form of
[§3.2.3](03-arrays-strings.md#323-pointers-to-whole-arrays)'s observation that `arr` and `&arr` share an address but not a
type.

#### Row-Major Against Column-Major

Row-major is a convention, not a law of nature. Fortran, MATLAB, Julia
and R store matrices in *column-major order*, where the *first* index
varies fastest and the offset is `r + c·R`. NumPy supports both: its
default `order='C'` is row-major and `order='F'` is column-major. The two
layouts are transposes of each other: the bytes of a column-major `A`
are exactly the bytes of a row-major `Aᵀ`.

| | C (row-major) | Fortran (column-major) |
|---|---|---|
| fastest-varying index | last (column) | first (row) |
| offset of element (r, c) in an R×C matrix | `r·C + c` | `r + c·R` |
| contiguous in memory | a row | a column |
| dimension a function must know | number of columns `C` | number of rows `R` |

The distinction matters whenever C code talks to numerical libraries.
The reference BLAS and LAPACK were written in Fortran and expect
column-major arrays; the CBLAS interface adds an explicit layout argument
(`CblasRowMajor` or `CblasColMajor`) so that C callers can say which
they mean. A C program that hands a row-major matrix to a column-major
routine silently gets the transpose.

**Example 4.5** (Row-major and column-major storage). The program
stores `A = [[1 2 3], [4 5 6]]` both ways and compares the column-major
copy with the row-major storage of `Aᵀ`:

```text
--- Example 4.5: Row-major and column-major storage
A = [[1 2 3], [4 5 6]]
row-major (C):           1 2 3 4 5 6
column-major (Fortran):  1 4 2 5 3 6
column-major A has the same bytes as row-major A^T: yes
```

Row-major reads a matrix like a line of English text; column-major
reads it like a newspaper column, top to bottom first.

#### Exercises

**Exercise 4.5.** For `int m[4][6]`, compute the byte offset of
`m[2][5]` from the start of `m`. Which of the two dimensions did you
need?

<details><summary>Answer</summary>

`(2·6 + 5)·4 = 68` bytes. Only the number of columns, 6, entered the
formula; the 4 rows did not.

</details>

**Exercise 4.6.** For `double x[10][10]`, how many bytes apart are
`x + 1` and `x`, `x[0] + 1` and `x[0]`, and `&x + 1` and `&x`?

<details><summary>Answer</summary>

`x + 1` steps one row of 10 doubles, 80 bytes. `x[0] + 1` steps one
double, 8 bytes. `&x + 1` steps the whole array, 800 bytes.

</details>

**Exercise 4.7.** A Fortran routine declares `A(5, 7)` and stores it in
column-major order. Using zero-based indices, at which element offset
does `A(3, 2)` sit? Where would the same coordinates sit in a C array
`double a[5][7]`?

<details><summary>Answer</summary>

Column-major: `r + c·R = 3 + 2·5 = 13`. Row-major: `r·C + c = 3·7 + 2 =
23`. The same matrix element is at different places in the two layouts.

</details>

**Exercise 4.8.** Write `void to_col_major(size_t R, size_t C, int
in[R][C], int out[R * C])` that converts a row-major matrix to
column-major storage. How can you test it with the course's
`matrix_transpose`?

<details><summary>Hint</summary>

The loop body is `out[r + c * R] = in[r][c];`. For a 3×3 input, the
result must have the same bytes as `matrix_transpose(in, t)` gives in
`t`, as Example 4.5 showed; compare with `memcmp`.

</details>

### 4.1.3 Indexing Beyond a Row: The Formal Rule

In memory the element after `a[0][2]` is `a[1][0]`, so it is tempting
to treat `a[0][3]` as `a[1][0]` and walk the matrix as nine ints from
`&a[0][0]`. The address is indeed the same; in the abstract machine of
the standard, the access is undefined behaviour.

#### Pointer Arithmetic Stays Inside One Array

C11 defines pointer arithmetic only within a single array object. If `P`
points to an element of an array, `P + n` is defined when the result
points to an element of the *same* array or one past its last element;
otherwise the behaviour is undefined, and even when the one-past pointer
is formed it "shall not be used as the operand of a unary `*`"
(C11 §6.5.6p8). *Undefined behaviour* (UB) means the standard places no
requirement at all on what the program does (§3.4.3), so the compiler is
entitled to assume it never happens.

Now apply the rule to `int a[3][3]`. The expression `a[0]` is an array
of 3 `int` and decays to a pointer into *that* array, the row. So:

- `&a[0][3]`, which is `a[0] + 3`, is the one-past-the-end pointer of
  row 0. Forming it is fine and comparing it with other pointers is
  fine, but reading through it is UB.
- `a[0] + 4` and anything further is outside row 0 and not one past its
  end, so even *forming* that pointer is UB.
- `a[0][5]` reads through such a pointer. Annex J.2 of the standard
  lists exactly this case among the undefined behaviours: "an array
  subscript is out of range, even if an object is apparently accessible
  with the given subscript (as in the lvalue expression `a[1][7]` given
  the declaration `int a[4][5]`)".

The same applies to the idiom `int *p = &m[0][0]; p[r * C + c]`. For
`r > 0` the pointer arithmetic leaves the first row, so the access is
formally UB even though the address computed is the right one, and not
only at the dereference: forming the pointer is already UB once it is
more than one past the end of the row.

Why outlaw something that "obviously works"? The rule gives the
optimizer a useful fact: in a loop over `m[0][j]` it may assume `j < 3`,
so the loop never touches row 1, and a value already loaded from
`m[1][0]` need not be reloaded. Think of every pointer as carrying an
invisible *provenance*, the array it was derived from, outside which its
arithmetic may not wander; [§5.3.1](05-pointers.md#531-pointer-provenance) takes up provenance in general.

There are three fully defined ways to treat the matrix as a flat run of
elements, and each one uses the *whole object* rather than one row as
its base:

1. Nested loops with two subscripts, the course's style, which never
   leave a row.
2. A `char *` to the whole object. C11 §6.3.2.3p7 guarantees that a pointer
   to an object converted to a character pointer points to its lowest
   byte, and that successive increments reach every remaining byte of
   the object. Offsets computed from `(char *)a` may therefore cover all
   36 bytes of the matrix.
3. `memcpy` the matrix into (or out of) a one-dimensional array.
   `memcpy` copies bytes of whole objects, so `memcpy(flat, a, sizeof a)`
   is defined, and `flat[r * 3 + c]` then indexes a genuine `int[9]`.

**Example 4.6** (Walking the whole matrix, the defined ways). The
program sums the course matrix three ways. The second loop computes each
element's byte offset from `(char *)a` and copies the four bytes into an
`int` with `memcpy`, which sidesteps any question of alignment or type:

```c
for (size_t i = 0; i < 9; i++) {
    int v;
    memcpy(&v, (char *)a + i * sizeof(int), sizeof v);
    sum_char += v;
}
```

```text
--- Example 4.6: Walking the whole matrix, the defined ways
nested loops:        sum = 45
bytes via (char *)a: sum = 45
memcpy to int[9]:    sum = 45, flat[5] = 6 = a[1][2]
a[0] + 3 == a[1] (one past row 0 is row 1's address): yes
```

All three give 45 = 9·10/2. The last line is the subtle one: comparing
`a[0] + 3` with `a[1]` is defined (C11 §6.5.9p6 allows a one-past-the-end
pointer to compare equal to the start of a following object), and they
hold the same address. Yet `*a[1]` reads `a[1][0]` while `*(a[0] + 3)`
is UB: same address, different permission.

#### What Sanitizers and Compilers Do

Usually `a[0][5]` "works": GCC loads from `(char *)a + 20`, which is
`a[1][2]`. That makes the bug dangerous, not acceptable. Three tools can
notice it.

- **UBSan's bounds check.** `-fsanitize=undefined` includes
  `-fsanitize=bounds`, which instruments array subscripts whenever the
  array's bound is known at compile time, including the inner dimension
  of `int a[3][3]`. A read of `a[0][c]` with `c` equal to 3 at run time
  stops the program with a report that index 3 is out of bounds for the
  type `int [3]`. The book's example programs are built with this check
  and with `-fno-sanitize-recover`, so such a read would abort them.
- **AddressSanitizer** does *not* catch it. ASan detects accesses
  outside an object, and `a[0][5]` is inside the matrix object `a`.
- **The compiler.** GCC's `-Warray-bounds` warns about out-of-range
  subscripts it can see at compile time, and
  `-Waggressive-loop-optimizations` warns when it has used the "no UB"
  assumption to cut short a loop whose later iterations would overrun.

When an index comes from outside (a file, a user, another module),
check it before use: two comparisons buy a clear error instead of a
silent read of the wrong element.

**Example 4.7** (A bounds-checked accessor). The program wraps the
access in a function that reports success:

```c
static bool mat_get(int m[][MAT_N], size_t rows, size_t r, size_t c, int *out)
{
    if (r >= rows || c >= MAT_N) return false;
    *out = m[r][c];
    return true;
}
```

```text
--- Example 4.7: A bounds-checked accessor
mat_get(a, 3, 1, 2) -> 6
mat_get(a, 3, 0, 3) -> rejected (out of range)
mat_get(a, 3, 3, 0) -> rejected (out of range)
mat_get(a, 3, 2, 2) -> 9
```

The probe `(0, 3)` is the "obviously harmless" `a[0][3]`, rejected along
with the wild `(3, 0)`. With `size_t` indices a negative value passed by
mistake becomes a huge unsigned number and fails the same test, so one
comparison per index covers both ends.

#### Exercises

**Exercise 4.9.** For `int m[3][3]`, which of these are defined?
(a) `int *p = &m[0][3];` (b) `int x = *p;` after (a). (c) `bool same =
(&m[0][3] == &m[1][0]);` (d) `int *q = m[0] + 4;`

<details><summary>Answer</summary>

(a) is defined: a one-past-the-end pointer of row 0. (b) is UB: it
dereferences that pointer (C11 §6.5.6p8). (c) is defined and yields true on
our platform (§6.5.9p6). (d) is UB: the result is neither in row 0 nor
one past it, so forming it is already undefined.

</details>

**Exercise 4.10.** Find the bug and give two defined fixes:

```c
int sum = 0;
for (int i = 0; i < 9; i++) sum += m[0][i];   /* int m[3][3] */
```

<details><summary>Answer</summary>

For `i ≥ 3` the subscript leaves row 0, which Annex J.2 lists as UB even
though the bytes exist; UBSan's bounds check reports index 3 out of
bounds for `int [3]`. Fixes: nested loops `for r, for c: sum += m[r][c]`,
or `memcpy` into `int flat[9]` and sum `flat`, or step through the bytes
from `(char *)m` as in Example 4.6.

</details>

**Exercise 4.11.** Why is `memcpy(flat, m, sizeof m)` defined when the
loop of Exercise 4.10 is not?

<details><summary>Answer</summary>

`memcpy` receives `m` converted to `const void *`, a pointer to the
whole 36-byte object, and copies `sizeof m` bytes of it as characters,
which C11 §6.3.2.3p7 permits across the entire object. No pointer derived
from a single row is ever moved past that row.

</details>

## 4.2 Passing Matrices to Functions

This sub chapter follows the course's matrices into its four functions,
explains the parameter types the compiler actually sees, shows how to
test matrix code, and resolves the `const` puzzle the course's source
comments mention.

### 4.2.1 Fixed-Size Parameters: The Course's Functions

The course fixes the size with `#define MAT_N 3`, and every function
takes parameters of the form `int m[MAT_N][MAT_N]`.

#### Why Every Dimension but the First Is Required

[§3.2.2](03-arrays-strings.md#322-array-parameters) showed that a parameter declared as an array is *adjusted* to
a pointer: `int arr[10]` in a parameter list means `int *arr`, and the 10
is ignored (C11 §6.7.6.3p7). The same adjustment applies to a 2-D array
parameter, but only to the outermost layer. The parameter

    void matrix_print(int m[MAT_N][MAT_N])

is adjusted to `int (*m)[3]`, a pointer to the first row. The first 3 is
discarded, exactly as the 10 was. The second 3 is part of the pointed-to
type and cannot be discarded: without it, `m + 1` would not know how far
to step, and `m[r][c]` could not compute `r·C + c`. That is why the C
grammar lets you write `int m[][MAT_N]` but not `int m[MAT_N][]`, and
why the course's DOCUMENTATION says that "a 2D array parameter must
declare every dimension except the first".

At the call `matrix_print(a)`, `a` decays to `&a[0]`, of type
`int (*)[3]`, so the types match. The callee receives an address and a
row length baked into the type, but not the number of rows; the course
functions know it only because `MAT_N` is a constant. Compare NumPy,
where every array carries `a.shape` at run time: a C fixed-size
parameter carries its row length in the *type*, free at run time, and
its row count nowhere. [§4.3.1](#431-variable-length-array-parameters) carries both at run time.

**Example 4.8** (What a matrix parameter really is). The program defines
a function with the same parameter as the course's and asks `_Generic`
for the type of `m` inside it; then it calls the course's own
`matrix_print`, which is quoted here in full from `main.c`:

```c
static void matrix_print(int m[MAT_N][MAT_N])
{
    for (int r = 0; r < MAT_N; r++) {
        printf("    ");
        for (int c = 0; c < MAT_N; c++) {
            printf("%4d", m[r][c]);
        }
        printf("\n");
    }
}
```

```text
--- Example 4.8: What a matrix parameter really is
inside show_param: m has type int (*)[3], sizeof *m = 12
matrix_print(a):
       1   2   3
       4   5   6
       7   8   9
```

`sizeof *m` is 12, one row. `sizeof m` would give 8, a pointer on LP64,
and GCC warns about that mistake with `-Wsizeof-array-argument`. The
`%4d` conversion pads each number to four characters so columns align.

#### `matrix_add` and `matrix_transpose`

Matrix addition is element-wise: `(A + B)_{rc} = A_{rc} + B_{rc}`. The course's
function is the direct transcription, a double loop over all `MAT_N²`
cells:

```c
static void matrix_add(int a[MAT_N][MAT_N], int b[MAT_N][MAT_N],
                       int out[MAT_N][MAT_N])
{
    for (int r = 0; r < MAT_N; r++) {
        for (int c = 0; c < MAT_N; c++) {
            out[r][c] = a[r][c] + b[r][c];
        }
    }
}
```

It does O(n²) work for an n×n matrix. The result goes into a
caller-supplied `out` array because a C function cannot return an array
(C11 §6.7.6.3p1): the caller provides the memory, the function fills it.

The *transpose* `Aᵀ` flips a matrix over its main diagonal, so
`(Aᵀ)_{rc} = A_{cr}`: rows become columns. The course writes it as a scatter,
reading `in` row by row and writing `out` column by column:

```c
static void matrix_transpose(int in[MAT_N][MAT_N], int out[MAT_N][MAT_N])
{
    for (int r = 0; r < MAT_N; r++) {
        for (int c = 0; c < MAT_N; c++) {
            out[c][r] = in[r][c];
        }
    }
}
```

**Example 4.9** (matrix_add and matrix_transpose on the course's
matrix). These are the first and last steps of the course's
`demo_matrices`:

```text
--- Example 4.9: matrix_add and matrix_transpose on the course's matrix
a + identity:
       2   2   3
       4   6   6
       7   8  10
transpose of a:
       1   4   7
       2   5   8
       3   6   9
```

Adding the identity matrix adds 1 to the diagonal only: 1, 5, 9 become
2, 6, 10. The transpose turns the first row 1 2 3 into the first column.
Note that `in` and `out` must be different arrays for the transpose to
work; Exercise 4.14 shows what happens when they are the same.

#### `matrix_multiply`: The Triple Loop

The matrix product `C = AB` is defined entrywise by the dot product of a
row of `A` with a column of `B`:

    C_{rc} = Σ_k A_{rk} B_{kc},   k = 0, …, n−1.

For n×n matrices that is n² entries, each a sum of n products, so n³
multiplications and as many additions: the operation is O(n³). The
course writes the formula literally, with the innermost loop running
over `k` and accumulating in a local variable:

```c
static void matrix_multiply(int a[MAT_N][MAT_N], int b[MAT_N][MAT_N],
                            int out[MAT_N][MAT_N])
{
    for (int r = 0; r < MAT_N; r++) {
        for (int c = 0; c < MAT_N; c++) {
            int dot = 0;
            for (int k = 0; k < MAT_N; k++) {
                dot += a[r][k] * b[k][c];
            }
            out[r][c] = dot;
        }
    }
}
```

[§4.4.1](#441-caches-loop-order-and-blocking) calls this loop order "ijk", after the textbook names
`i`, `j`, `k`. Accumulating into `dot` and storing once needs no prior
zeroing of `out` and keeps the running sum in a register.

**Example 4.10** (matrix_multiply on a non-symmetric pair). The course
demo multiplies by the identity, which is a weak test ([§4.2.2](#422-testing-matrix-code)). Here the
second factor is a non-symmetric matrix `b`:

```text
--- Example 4.10: matrix_multiply on a non-symmetric pair
b:
       2   0   1
       1   3   0
       0   1   4
a * b:
       4   9  13
      13  21  28
      22  33  43
out[1][2] = 4*1 + 5*0 + 6*4 = 28
```

Each entry can be checked by hand: entry (1, 2) takes row 1 of `a`, (4,
5, 6), and column 2 of `b`, (1, 0, 4), and their dot product is 4 + 0 +
24 = 28. The program compares all nine entries with a table computed by
hand.

#### Exercises

**Exercise 4.12.** Write `void matrix_scale(int k, int m[MAT_N][MAT_N])`
that multiplies every element by `k` in place, in the course's style.
Why can it safely work in place when `matrix_multiply` cannot?

<details><summary>Hint</summary>

The body is `m[r][c] *= k;` in a double loop. Each output element depends
only on the same input element, so overwriting it never destroys a value
another element still needs. A product's entry depends on a whole row
and column.

</details>

**Exercise 4.13.** Compute `a·a` for the course matrix
`a = [[1 2 3], [4 5 6], [7 8 9]]` by hand, at least the first row.

<details><summary>Answer</summary>

Row 0 of `a` is (1, 2, 3). Against the columns (1, 4, 7), (2, 5, 8) and
(3, 6, 9) it gives 30, 36, 42. The full product is
`[[30 36 42], [66 81 96], [102 126 150]]`.

</details>

**Exercise 4.14.** Predict the result of `matrix_transpose(a, a)` for the
course matrix. Is the call undefined behaviour?

<details><summary>Answer</summary>

It is defined: the parameters are not `restrict`-qualified, so they may
alias. But the loop for `r = 0` copies row 0 into column 0, overwriting
`a[1][0]` and `a[2][0]` before they are read, and later iterations copy
those new values back. The result is the symmetric
`[[1 2 3], [2 5 6], [3 6 9]]`: the upper triangle mirrored down. An
in-place transpose must swap `a[r][c]` with `a[c][r]` for `c > r` only.

</details>

**Exercise 4.15.** What does `matrix_multiply(a, b, a)` produce in row 0,
with `b` from Example 4.10?

<details><summary>Answer</summary>

`out[0][0]` = 4 is written into `a[0][0]` before `out[0][2]` reads
`a[0][0]` again. Row 0 comes out as 4 9 16 instead of 4 9 13, and later
rows read corrupted values as well. The fix is a temporary result
matrix, then a copy.

</details>

### 4.2.2 Testing Matrix Code

Matrix code is easy to get almost right: one swapped index letter gives
a function that compiles, runs and returns a plausible matrix. This
section chooses test cases that such bugs cannot survive.

#### Why the Identity Test Is Weak

The course demo checks `matrix_multiply` by computing `a * identity`,
which "should equal a". That catches gross failures, but the identity
is *symmetric*, `Iᵀ = I`, and a symmetric input cannot distinguish
`b[k][c]` from `b[c][k]`: both read the same value.

Consider the bug of writing `b[c][k]` where `b[k][c]` was meant. The
buggy loop computes `Σ_k A_{rk} B_{ck}`, which is `(ABᵀ)_{rc}`: it
multiplies by the transpose of `b`. Whenever `b` is symmetric the bug
is invisible, and `I` is symmetric.

A good test is one that a *plausible* wrong program fails. The analogy
is a driving test that only ever asks the candidate to drive straight
ahead: someone who cannot steer left will pass it. To catch a left-right
mix-up, the test must contain a turn whose direction matters.

**Example 4.11** (A transposed-index bug that the identity test misses).
The program defines `matrix_multiply_buggy`, identical to the course's
function except for the subscript `b[c][k]`, and runs both versions on
two tests:

```text
--- Example 4.11: A transposed-index bug that the identity test misses
test a * I == a:     correct passes, buggy passes
test a * b == hand:  correct 0 mismatches, buggy 9 mismatches
buggy a * b (really a * b^T):
       5   7  14
      14  19  29
      23  31  44
```

The identity test passes both. Against the hand-computed product the
buggy version is wrong in all nine entries, and the program confirms it
computed exactly `a·bᵀ`. The wrong answers are close to the right ones
(5 for 4, 14 for 13), so a human "eyeballing" the output could miss
them too.

#### Algebraic Properties as Tests

Hand-computed tables do not scale. A stronger approach tests
*properties*: identities that hold for every input. Linear algebra
supplies many.

| property | what it exercises |
|---|---|
| `(AB)ᵀ = BᵀAᵀ` | multiply and transpose together, index order in both |
| `(Aᵀ)ᵀ = A` | transpose is an involution |
| `AI = IA = A` | the identity on both sides (weak alone, as shown) |
| `AB ≠ BA` in general | the arguments are not accidentally swapped |
| `(A + B)C = AC + BC` | add and multiply consistent |

The first is the most useful. The reversal of order on
the right is what gives it teeth: a multiply that transposes an argument,
or a transpose that does nothing, breaks it for any non-symmetric pair.
This is *property-based testing*; tools such as QuickCheck (Haskell) and
Hypothesis (Python) generate the random inputs, and in C it is a loop
over seeded random matrices. With `int` entries this small, arithmetic
is exact and `memcmp` can compare whole matrices; for `double` matrices
[§4.4.2](#442-complex-matrices-the-pauli-algebra) shows how to choose inputs whose results are still exact.

**Example 4.12** (Algebraic properties as tests). The program checks the
first four properties of the table with the course's functions:

```text
--- Example 4.12: Algebraic properties as tests
(ab)^T == b^T a^T : yes
(a^T)^T == a      : yes
a I == I a == a   : yes
a b == b a        : no
b * a:
       9  12  15
      13  17  21
      32  37  42
```

Compare `b * a` with `a * b` from Example 4.10: only entry (1, 0)
agrees.
Matrix multiplication is not commutative, and a test that expects `ab ≠
ba` would catch a function that swapped its arguments. The program also
checks `b * a` against a hand computation.

#### Exercises

**Exercise 4.16.** Another plausible bug reads `a[k][r]` instead of
`a[r][k]`. Does it pass the course's identity demo `a * identity`? What
does it compute?

<details><summary>Answer</summary>

It computes `Σ_k A_{kr} B_{kc} = (AᵀB)_{rc}`. With `B = I` that is `Aᵀ`,
which differs from the non-symmetric course matrix, so this bug *does*
fail the identity demo. The identity test catches errors in the first
argument's indices but not in the second's.

</details>

**Exercise 4.17.** Find a 3×3 test matrix `E` with a single nonzero
entry such that `A·E` reveals the `b[c][k]` bug of Example 4.11 for any
`A` with a nonzero first column.

<details><summary>Answer</summary>

Take `E` with `E_{01} = 1` and zeros elsewhere. Then `(AE)_{r1} = A_{r0}`:
the product copies column 0 of `A` into column 1 and zeros the rest. The
buggy version computes `AEᵀ`, which copies column 1 of `A` into column 0
instead, so the two results differ. The example program checks this.

</details>

**Exercise 4.18.** Why is comparing two `int` matrices with `memcmp`
sound, while comparing two `double` matrices with `memcmp` is not, even
when both were computed exactly?

<details><summary>Answer</summary>

`int` has no padding bits on our platform and each value has one
representation. A `double` has two zeros, `+0.0` and `−0.0`, which
compare equal with `==` but differ in their sign bit, and a NaN is
unequal to itself under `==` but may compare equal bytewise. Compare
doubles element by element with `==` or with a tolerance.

</details>

### 4.2.3 The `const` Quirk

A function that only reads a matrix ought to say so with `const`, as
[Chapter 3](03-arrays-strings.md)'s `array_sum(const int *arr, size_t len)` does. The course's
matrix functions do not, and a source comment explains why.

#### Why `int (*)[N]` Does Not Convert to `const int (*)[N]`

Suppose `matrix_print` were declared to take `const int m[MAT_N][MAT_N]`.
After adjustment the parameter type is `const int (*)[3]`, "pointer to
array of 3 `const int`". The argument `a` has type `int (*)[3]` after
decay. Passing an argument converts it as if by assignment (C11 §6.5.2.2p7),
and the constraint for assigning one pointer to another (§6.5.16.1p1)
requires that both point to *compatible* types and that the target's
pointed-to type has all the qualifiers of the source's. That is the rule
that lets `int *` convert silently to `const int *`: the pointed-to types
are `int` and `const int`, the unqualified versions are compatible, and
`const` is only added.

For a pointer to an array, the pointed-to types are `int[3]` and
`const int[3]`. In C11 a qualifier on an array type applies to its
elements, not to the array itself (C11 §6.7.3p9), so `const int[3]` is an
*unqualified* array type whose elements are `const int`. The qualifier
sits one level too deep to count as "added at the first level", and the
two array types are not compatible either, because compatible array types
need compatible element types (§6.7.6.2p6) and `int` and `const int` are
not compatible (§6.7.3p10). The conversion therefore violates a
constraint, and a conforming compiler must issue a diagnostic.

In the block-of-flats picture, C11 can put a "read only" sticker on a
door but not on a corridor; stickers on every door of a corridor make it
a different kind of corridor. GCC accepts the call silently under
`-std=c11 -Wall -Wextra`; with `-pedantic`, which the course's Makefile
uses, it warns about "pointers to arrays with different qualifiers"
being invalid in ISO C before C23. C23 removes the problem: it adopted proposal N2607,
under which an array type and its element type are always identically
qualified, so `int (*)[3]` converts to `const int (*)[3]` just as `int *`
converts to `const int *`. The same GCC accepts the call silently with
`-std=c2x -pedantic`.

The course's comment above `matrix_print` summarizes all of this:

```c
/*
 * Note: these parameters are not declared `const int [N][N]` because,
 * before C23, C does not allow passing a non-const 2D array to such a
 * parameter without a warning — a well-known quirk of the language.
 */
```

**Example 4.13** (A const-correct function and the cast it needs). The
program declares `matrix_trace` with a `const` parameter and calls it
with an explicit cast, which is always allowed and draws no diagnostic:

```c
static int matrix_trace(const int m[MAT_N][MAT_N])
{
    int t = 0;
    for (int i = 0; i < MAT_N; i++) t += m[i][i];
    return t;
}
...
int tr = matrix_trace((const int (*)[MAT_N])a);
```

```text
--- Example 4.13: A const-correct function and the cast it needs
matrix_trace((const int (*)[3])a) = 15
```

The *trace* is the sum of the diagonal, 1 + 5 + 9 = 15. The cast only
adds `const` here, but a cast would equally silence a genuinely wrong
conversion, such as from `int (*)[4]`.

#### Ways Around the Quirk

Four approaches are in use, each with a cost.

| approach | cost |
|---|---|
| non-`const` parameters (the course) | the function's signature no longer documents that it only reads |
| an explicit cast at every call | casts hide real type errors |
| compile as C23 | needs a recent compiler; not an option for C11 code bases |
| wrap the matrix in a `struct` | element access becomes `m->v[r][c]` |

The struct wrapper fixes a second limitation too. A pointer to a struct
converts to a pointer to `const` struct with no fuss, and, unlike an
array, a struct can be assigned, passed by value and returned: the
matrix gets the value semantics of an `int`. [§6.1.3](06-structs-enums-unions.md#613-structs-as-values) treats structs in
depth.

**Example 4.14** (Wrapping the matrix in a struct). The program defines

```c
typedef struct {
    int v[MAT_N][MAT_N];
} Mat3;

static int  mat3_trace(const Mat3 *m);
static Mat3 mat3_mul(const Mat3 *a, const Mat3 *b);   /* returns by value */
```

and exercises assignment, `const` access and return by value:

```text
--- Example 4.14: Wrapping the matrix in a struct
sizeof(Mat3) = 36, sizeof(int[3][3]) = 36
after copy = ma; copy.v[0][0] = 100: ma.v[0][0] = 1, copy.v[0][0] = 100
mat3_trace(&ma) = 15 (no cast needed)
mat3_mul(&ma, &mb) returned by value equals matrix_multiply(a, b): yes
```

The struct is 36 bytes, like the bare array, on our platform (the
standard permits trailing padding, C11 §6.7.2.1p17, so this is not
guaranteed). `copy = ma` copies all nine elements; with bare arrays it
would not compile, because an array is not a modifiable lvalue
(§6.3.2.1p1). For large matrices, pass and return by pointer instead.

#### Exercises

**Exercise 4.19.** Does `const int (*p)[3] = a;` (with `int a[3][3]`)
compile under `gcc -std=c11 -pedantic`? Under `-std=c2x -pedantic`?

<details><summary>Answer</summary>

Under C11 it is a constraint violation and GCC with `-pedantic` warns
about pointers to arrays with different qualifiers; without `-pedantic`
GCC accepts it silently. Under C23 rules it is a plain qualification
conversion and compiles without a diagnostic.

</details>

**Exercise 4.20.** Why does `const int *p = a[0];` compile cleanly under
C11 while `const int (*q)[3] = a;` does not?

<details><summary>Answer</summary>

`a[0]` decays to `int *`, and converting `int *` to `const int *` adds a
qualifier to the pointed-to type at the first level, which C11 §6.5.16.1p1
allows. For `q` the pointed-to type is an array, and the `const` would
have to be added to the array's element type, one level deeper.

</details>

**Exercise 4.21.** Write `Mat3 mat3_transpose(const Mat3 *m)`. How would
you test it against the course's function?

<details><summary>Answer</summary>

```c
static Mat3 mat3_transpose(const Mat3 *m)
{
    Mat3 out;
    for (int r = 0; r < MAT_N; r++)
        for (int c = 0; c < MAT_N; c++) out.v[c][r] = m->v[r][c];
    return out;
}
```

Copy the course matrix into a `Mat3`, transpose both ways, and compare
`out.v` with `matrix_transpose`'s result using `memcmp`; the example
program does this.

</details>

## 4.3 Runtime-Sized Matrices

Real programs read the matrix size from a file or a command line, so
the column count that [§4.2.1](#421-fixed-size-parameters-the-courses-functions) baked into the parameter type is unknown at
compile time. C99 answered with *variably modified types*, whose array
bounds are run-time values. This sub chapter uses them for parameters
and heap matrices and compares them with the flat array and the array of
row pointers.

### 4.3.1 Variable-Length Array Parameters

A *variable-length array* (VLA) is an array whose length is a run-time
expression (C11 §6.7.6.2p4). Its most valuable use is as a parameter type.

#### The Signature `void f(size_t n, double a[n][n])`

In a parameter list, a later parameter may use an earlier one in its
array bounds:

```c
static void matmul_rect(size_t n, size_t m, size_t p,
                        int a[n][m], int b[m][p], int out[n][p]);
```

The parameter `a` is adjusted, as before, to a pointer to its first row,
here `int (*a)[m]`, and `a[r][k]` computes `r·m + k` with the run-time
`m`. The bounds are evaluated each time the function is entered
(C11 §6.7.6.2p5), so one function serves every shape. The size parameters
must come first, because an identifier is in scope only after its
declaration.

Compared with the fixed `MAT_N`, the generated code changes only in
that the stride is a register value instead of a constant. Unlike a
NumPy array, the matrix still does not carry its shape: the caller
passes it, and a wrong size is a bug the compiler cannot catch. What
VLA parameters add is `a[r][c]` syntax for any size, and a `sizeof` of a
VLA row computed at run time (C11 §6.5.3.4p2).

**Example 4.15** (A VLA-parameter multiply for any shape). The program
multiplies a 2×3 matrix by a 3×2 matrix, the shapes that make sense for
`AB` (the inner dimensions agree), and asks a VLA function for
`sizeof a[0]`:

```text
--- Example 4.15: A VLA-parameter multiply for any shape
(2x3) * (3x2) =
     58  64
    139 154
inside the callee, sizeof a[0] = 12 for a 2x3 int matrix
```

Entry (0, 0) is `1·7 + 2·9 + 3·11 = 58`. The row size 12 is three `int`,
computed from the parameter `cols` when the function ran. The same
`matmul_rect` called with `n = m = p = 3` reproduces the course's
`matrix_multiply` (Exercise 4.22).

#### An Optional Feature: `__STDC_NO_VLA__`

VLAs were mandatory in C99. C11 made them optional (§6.10.8.3): an
implementation that does not support them defines the macro
`__STDC_NO_VLA__` to 1. Microsoft's C compiler is the best-known
implementation that takes this option. C23 moved half-way back: variably
modified *types*, which include VLA parameters and pointers such as
`double (*h)[n]`, are mandatory again, while automatic VLA *objects*
(`double tmp[n][n];` inside a function) stay optional. The same section
of C11 defines `__STDC_NO_COMPLEX__` for `<complex.h>`, which [§4.4.2](#442-complex-matrices-the-pauli-algebra)
uses. Portable code tests these macros and falls back to flat indexing
([§4.3.2](#432-matrices-on-the-heap)) if needed.

**Example 4.16** (Asking the implementation about optional features).
The program tests both macros with `#ifdef`:

```text
--- Example 4.16: Asking the implementation about optional features
__STDC_VERSION__ = 201112L
__STDC_NO_VLA__ is not defined: variable-length arrays are available
__STDC_NO_COMPLEX__ is not defined: <complex.h> is available
```

`201112L` identifies C11. The two "not defined" lines are facts about
GCC and glibc, not about C.

#### Exercises

**Exercise 4.22.** Make `matrix_multiply` generic in size with VLA
parameters, and verify it against the fixed-size version on the course
matrices.

<details><summary>Answer</summary>

```c
static void matmul_vla(size_t n, int a[n][n], int b[n][n], int out[n][n])
{
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < n; c++) {
            int dot = 0;
            for (size_t k = 0; k < n; k++) dot += a[r][k] * b[k][c];
            out[r][c] = dot;
        }
}
```

With `n = 3`, `matmul_vla(3, a, b, out)` and `matrix_multiply(a, b,
out2)` give identical arrays; the example program compares them with
`memcmp`.

</details>

**Exercise 4.23.** Why must `n` come before `a` in `void f(size_t n,
double a[n][n])`? What does `void g(double a[n][n], size_t n)` mean?

<details><summary>Answer</summary>

An identifier's scope begins after its declarator, so in `g` the `n` in
`a[n][n]` is not the parameter: it refers to some `n` at file scope, or
is an error if there is none. GCC has an extension (forward parameter
declarations) for this case, but standard C requires the sizes first.

</details>

**Exercise 4.24.** Inside `size_t row_bytes(size_t rows, size_t cols,
int a[rows][cols])`, what is `sizeof a[0]` when called with `cols = 7`?
What is `sizeof a`?

<details><summary>Answer</summary>

`a[0]` is a VLA row of 7 `int`, so `sizeof a[0]` is 28, computed at run
time. `sizeof a` is the size of the adjusted pointer, 8 on our platform,
whatever `rows` is.

</details>

### 4.3.2 Matrices on the Heap

A runtime-sized matrix needs storage of a runtime size. There are three
ways to get it, and they differ in how many allocations they make, where
the rows lie, and how the program indexes them.

#### One Heap Block: `double (*h)[n]`

The best of the three combines `malloc` with a pointer to a VLA row:

```c
size_t n = 5;
double (*h)[n] = malloc(sizeof(double[n][n]));
if (h == NULL) { /* handle the failure */ }
h[r][c] = 1.0 / (double)(r + c + 1);
...
free(h);
```

`h` points to the first row of an n×n matrix that lives in a single
block. `sizeof(double[n][n])` is evaluated at run time and equals
`n·n·sizeof(double)`. (The parentheses are required: `sizeof` applied
to a type name is `sizeof ( type-name )`, C11 §6.5.3p1, so
`sizeof double[n][n]` does not compile.) One `malloc`, one `free`, rows
contiguous and in row-major order, and `h[r][c]` indexing with no
arithmetic by hand. It is the hotel front desk of [§7.1.2](07-dynamic-memory.md#712-the-allocation-functions) handing out
one suite of `n²` rooms on one key, rather than `n` separate rooms.

**Example 4.17** (A Hilbert matrix in one heap block). The *Hilbert
matrix* `H_{rc} = 1/(r + c + 1)` is a classic test of numerical linear
algebra, famous for being badly conditioned. The program builds the 5×5
case:

```text
--- Example 4.17: A Hilbert matrix in one heap block
sizeof(double[n][n]) = 200 bytes for n = 5; row stride = 40 bytes
   1.0000 0.5000 0.3333 0.2500 0.2000
   0.5000 0.3333 0.2500 0.2000 0.1667
   0.3333 0.2500 0.2000 0.1667 0.1429
   0.2500 0.2000 0.1667 0.1429 0.1250
   0.2000 0.1667 0.1429 0.1250 0.1111
h[3][4] = 0.125 = 1/8 exactly: yes
```

The block is 5·5·8 = 200 bytes and rows are 40 bytes apart: the address
formula of [§4.1.2](#412-row-major-layout) with a run-time `C`. The test `h[3][4] == 0.125` may
use `==` because 1/8, a power of two, is exact in binary floating point.

#### Why Not a VLA on the Stack

A VLA can also be declared as a local variable, `double tmp[n][n];`. It
then lives on the *stack*, the region where each function call's local
variables are pushed and popped like a pile of plates. The stack is
small: on Linux the main thread's default limit is 8 MiB (`ulimit -s`
8192 KiB, a platform setting, not a C rule). An automatic VLA takes
whatever `n` demands and has no way to report failure: if it is too
big, the program typically dies with a segmentation fault. `malloc`
returns `NULL` instead and lets the program recover.

**Example 4.18** (How big a VLA the default 8 MiB stack could hold). The
program evaluates `sizeof(double[n][n])` for a few `n`. Evaluating a VLA
type's size allocates nothing:

```text
--- Example 4.18: How big a VLA the default 8 MiB stack could hold
stack limit (ulimit -s 8192): 8388608 bytes
   n   sizeof(double[n][n])   fits?
  512                2097152   yes, 6291456 bytes to spare
 1023                8372232   yes, 16376 bytes to spare
 1024                8388608   no
 2048               33554432   no
largest n with n*n*8 < 8 MiB: 1023
```

At n = 1024 the matrix alone is the whole 8 MiB, and the stack also
holds every caller's frame; at 1023 only 16,376 bytes remain. The moral:
use variably modified *types* freely, and get the storage from `malloc`.

#### The Flat Array with Manual Indexing

Before C99, and in code that must also compile as C++ (which has no
VLAs), the usual runtime matrix is a one-dimensional block indexed by
hand:

```c
int *flat = malloc(rows * cols * sizeof *flat);
#define IDX(r, c) ((r) * cols + (c))
flat[IDX(r, c)] = ...;
```

This is what the compiler does for `h[r][c]`, written out by hand: the
same layout, but every access repeats the formula, and a slip such as
`r * rows + c` is easy to make and hard to see. (A real program also
checks `rows * cols` for overflow before `malloc`; see [§7.4.2](07-dynamic-memory.md#742-amortized-cost-and-growth-policy).)

**Example 4.19** (A flat array with manual indexing). The program fills
a 3×4 flat block with `10r + c` and then views the same memory through a
pointer to a VLA row, `int (*view)[cols] = (int (*)[cols])flat;`:

```text
--- Example 4.19: A flat array with manual indexing
flat[IDX(r, c)] = 10*r + c for a 3x4 matrix:
      0   1   2   3
     10  11  12  13
     20  21  22  23
flat[IDX(2, 1)] = 21, view[2][1] = 21, same object: yes
```

`IDX(2, 1)` is `2·4 + 1 = 9`, and `view[2][1]` names the same `int`:
two notations for one layout.

#### Arrays of Row Pointers

The third technique allocates each row separately and keeps an array of
pointers to the rows, type `int **`. It is what Python's list of lists
looks like in memory, and it is the only one of the three in which rows
may have different lengths: a *jagged* array.

**Example 4.20** (Pascal's triangle as a jagged array of row pointers).
Row `r` of Pascal's triangle has `r + 1` entries, so the program
allocates exactly that much per row and fills each entry from the row
above:

```c
int **tri = malloc(PR * sizeof *tri);
for (int r = 0; r < PR; r++) {
    tri[r] = malloc((size_t)(r + 1) * sizeof **tri);   /* checked for NULL */
    tri[r][0] = tri[r][r] = 1;
    for (int c = 1; c < r; c++) tri[r][c] = tri[r - 1][c - 1] + tri[r - 1][c];
}
```

```text
--- Example 4.20: Pascal's triangle as a jagged array of row pointers
  row 0: 1   (sum 1)
  row 1: 1 1   (sum 2)
  row 2: 1 2 1   (sum 4)
  row 3: 1 3 3 1   (sum 8)
  row 4: 1 4 6 4 1   (sum 16)
  row 5: 1 5 10 10 5 1   (sum 32)
  row 6: 1 6 15 20 15 6 1   (sum 64)
malloc calls: 8; bytes: 56 pointers + 112 ints = 168 (a 7x7 int array: 196)
```

Row `r` sums to `2^r`, as the binomial theorem predicts. The jagged
array stores 28 `int` instead of 49, but pays 56 bytes of pointers (8
each on LP64) and eight allocations, each to be checked and freed; if
row 4 fails, rows 0 to 3 and the pointer array must be released first.
The three techniques compare as follows:

| | one block `T (*)[n]` | flat `T *` + `IDX` | row pointers `T **` |
|---|---|---|---|
| allocations | 1 | 1 | rows + 1 |
| rows contiguous | yes | yes | no, scattered |
| indexing | `h[r][c]` | `flat[r*C + c]` | `p[r][c]` (two loads) |
| jagged rows | no | no | yes |
| needs VLA types | yes | no | no |

For a rectangular matrix the single block wins on every row except
portability to compilers without VLAs. Row pointers make each access two
dependent memory loads, the pointer and then the element, and scatter
the rows across the heap, which defeats the caches of [§4.4.1](#441-caches-loop-order-and-blocking).

#### Exercises

**Exercise 4.25.** Find the bug: `double (*h)[n] = malloc(n *
sizeof(double));` for `n = 5`. How many bytes are allocated, and how
many are needed?

<details><summary>Answer</summary>

It allocates one row, 40 bytes, while the matrix needs `sizeof(double[n][n])`
= 200. Writing `h[1][0]` is already a heap-buffer overflow, which
AddressSanitizer reports. Writing `malloc(sizeof *h * n)` (row size times
row count) or `malloc(sizeof(double[n][n]))` avoids the mistake.

</details>

**Exercise 4.26.** What is the largest square matrix of doubles that fits
in 1 MiB?

<details><summary>Answer</summary>

`8n² ≤ 1,048,576` gives `n ≤ 362.04`, so `n = 362`.

</details>

**Exercise 4.27.** A 1000×1000 `int` matrix is stored as row pointers.
How many `malloc` calls does it take, and how many bytes go to pointers?

<details><summary>Answer</summary>

1001 calls (one for the pointer array, one per row) against 1 for a
single block, and 1000 × 8 = 8000 bytes of pointers on LP64.

</details>

**Exercise 4.28.** A lower-triangular n×n matrix (entries with `c ≤ r`)
can be stored *packed* in a flat array, row after row. How many elements
does it need, and what is the index of `(r, c)`? Evaluate both for
`n = 7` and `(6, 3)`.

<details><summary>Answer</summary>

Rows 0 to `r − 1` hold `1 + 2 + … + r = r(r + 1)/2` elements, so `(r, c)`
is at `r(r + 1)/2 + c`, and the whole matrix needs `n(n + 1)/2`. For
`n = 7` that is 28 elements, the same count as Pascal's triangle in
Example 4.20, and `(6, 3)` is at 21 + 3 = 24.

</details>

## 4.4 Performance and Numerical Matrices

Two programs doing the same arithmetic on the same matrices can differ
in speed a hundredfold, depending on the order in which they touch
memory. The sub chapter ends with complex matrices and exact tests.

### 4.4.1 Caches, Loop Order and Blocking

A processor multiplies far faster than main memory delivers numbers.
Between the two sit the *caches*, small fast memories holding recently
used data, and a matrix loop is fast when its data is already there.

#### Cache Lines and Stride

Memory moves between main memory and the cache in fixed blocks called
*cache lines*, 64 bytes on x86-64 (a hardware fact, not a C one). Reading
one `double` brings in its whole line, so the next seven doubles in
memory arrive free. A loop that walks memory with stride 8 bytes uses
every byte of every line it fetches; a loop with stride 8 KiB uses 8
bytes of each 64-byte line and wastes the rest. The analogy is a
librarian who brings a whole shelf whenever you ask for one book: reading
along a shelf is cheap, while picking one book from each of a thousand
shelves costs a thousand trips.

Now apply this to `C = AB` with n×n doubles, n = 1024. In the course's
loop order, here called *ijk* (the innermost loop over `k`), the inner
loop reads `A[i][k]` along a row, stride 8 bytes, and `B[k][j]` down a
column, stride `8n` = 8,192 bytes: every iteration touches a new line of
`B`. Swapping the two inner loops gives *ikj*:

```c
for (size_t i = 0; i < n; i++)
    for (size_t k = 0; k < n; k++) {
        double aik = a[i][k];
        for (size_t j = 0; j < n; j++) c[i][j] += aik * b[k][j];
    }
```

Now the inner loop runs along row `k` of `B` and row `i` of `C`, both
with stride 8. This is called *loop interchange*, and it is legal here
because each `c[i][j]` still receives the same terms.

**Example 4.21** (Cache lines touched by one inner loop, N = 1024
doubles). The program counts how many distinct 64-byte lines one
complete inner loop touches, from the address sequence each array
reference generates:

```text
--- Example 4.21: Cache lines touched by one inner loop, N = 1024 doubles
row of 1024 doubles = 8192 bytes = 128 lines of 64 bytes; column stride = 8192 bytes
order  inner loop        lines of A  lines of B  lines of C  lines per iteration
ijk    k: A[i][k] B[k][j]       128        1024           0                1.125
ikj    j: B[k][j] C[i][j]         0         128         128                0.250
```

ijk touches a new line of `B` on every iteration plus one of `A` every
8; ikj touches one of `B` and one of `C` every 8 iterations, 0.25 lines
per iteration against 1.125, and uses every line completely. (`A[i][k]`
is held in a register.)

#### Interchange Changes Speed, Not Results

Floating-point addition is not associative, so reordering a computation
usually changes its rounding. Loop interchange is an exception worth
understanding. For a fixed entry `c[i][j]`, ijk adds the terms for
`k = 0, 1, …, n−1` in that order, starting from 0. In ikj, the same entry
receives its terms one per pass of the `k` loop, again for `k = 0, 1, …`
in order, starting from 0. The sequence of floating-point operations on
each entry is identical, so the results are identical bit for bit. (This
relies on the compiler not fusing the multiply and add into one `fma`
instruction or reassociating the sum; GCC does neither under
`-std=c11 -O2` on x86-64 without `-ffast-math` or `-march` flags that
enable FMA.)

**Example 4.22** (ijk and ikj compute the same doubles). The program
fills two 64×64 matrices with seeded pseudo-random values and multiplies
them both ways:

```text
--- Example 4.22: ijk and ikj compute the same doubles
N = 64, entries pseudo-random in [-1, 1), seed 12345
max |C_ijk - C_ikj| = 0; bitwise identical: yes
```

The program prints no timings, since they vary between machines. Run
the two orders yourself without sanitizers (Exercise 4.29) and the ikj
version is typically several times faster for n = 1024.

#### Blocking (Tiling)

Loop interchange fixes the stride but not the reuse. In ikj, each pass
over `i` streams all of `B` through the cache, n² doubles, and for large
n those are evicted before the next pass needs them again. Total
traffic is about n³ doubles. *Blocking*, or *tiling*, splits the
matrices into b×b tiles and multiplies tile by tile, choosing b so that
the tiles in use fit in the cache together. Each tile of `B` is then
reused b times while it is resident, and traffic falls from O(n³) to
O(n³/b).

```c
for (size_t ii = 0; ii < n; ii += bs)
    for (size_t kk = 0; kk < n; kk += bs)
        for (size_t jj = 0; jj < n; jj += bs)
            for (size_t i = ii; i < ii + bs && i < n; i++)
                for (size_t k = kk; k < kk + bs && k < n; k++) {
                    double aik = a[i][k];
                    for (size_t j = jj; j < jj + bs && j < n; j++)
                        c[i][j] += aik * b[k][j];
                }
```

Three 32×32 tiles of doubles take 3·32²·8 = 24,576 bytes, which fits a
typical 32 KiB level-1 data cache. Because the `kk` loop is outside the
`jj` loop, each `c[i][j]` still receives its terms in increasing `k`,
so the result again equals ikj bit for bit.

**Example 4.23** (Blocked multiplication, b = 32):

```text
--- Example 4.23: Blocked multiplication, b = 32
N = 96, b = 32: 27 tile products of 32x32
three 32x32 tiles of doubles = 24576 bytes (an L1 data cache of 32 KiB holds 32768)
blocked result bitwise equal to ikj: yes
```

`(96/32)³ = 27` tile products. The program also checks a tile size of
40, which does not divide 96, to confirm that the `&& i < n` guards
handle ragged edge tiles.

#### Arithmetic Intensity and the Roofline

*Arithmetic intensity* is the number of floating-point operations per
byte moved from memory. A loop with intensity `I` on a machine with
memory bandwidth `W` cannot exceed `I·W` flop/s, however fast its
arithmetic units; nor can it exceed their peak `P`. The attainable rate
is `min(P, I·W)`, a model called the *roofline* (Williams, Waterman and
Patterson, 2009). Each multiply-add is 2 flops:

- ijk fetches a new 64-byte line of `B` per multiply-add: `I = 2/64`.
- ikj streams one new double of `B` per multiply-add: `I = 2/8 = 0.25`.
- Blocked, each tile product does `2b³` flops and moves `2b²` doubles
  (a tile of `A` and one of `B`), so total traffic is `16n³/b` bytes and
  `I = b/8`.

**Example 4.24** (Arithmetic intensity and a roofline estimate). The
program evaluates the model for an illustrative machine with 20 GB/s of
memory bandwidth and a 100 GFLOP/s peak:

```text
--- Example 4.24: Arithmetic intensity and a roofline estimate
model machine: memory bandwidth 20 GB/s, peak 100 GFLOP/s
scheme            bytes per 2 flops  flop/byte  attainable GFLOP/s
ijk (new line)               64.000      0.031               0.625
ikj (streaming)               8.000      0.250               5.000
blocked b = 16                1.000      2.000              40.000
blocked b = 32                0.500      4.000              80.000
blocked b = 64                0.250      8.000             100.000
```

The same arithmetic spans 0.6 to 100 GFLOP/s depending only on memory
traffic: intensity is what separates roughly 1 GFLOP/s from 100 GFLOP/s
on one machine. Tuned BLAS libraries add register blocking and SIMD
(Goto and van de Geijn, 2008); for real work, call them.

#### Exercises

**Exercise 4.29.** Time ijk against ikj for N = 1024 without sanitizers
(`-O2`, using `clock_gettime`). Explain the ratio in cache lines touched
per inner iteration.

<details><summary>Hint</summary>

ijk: one new line of `B` per iteration (stride 8 KiB). ikj: one new line
every 8 iterations, for each of `B` and `C`. Expect a ratio of several,
depending on the machine's caches and prefetchers.

</details>

**Exercise 4.30.** In the order *jki* (innermost loop over `i`), how many
new cache lines does each inner iteration touch for n = 1024?

<details><summary>Answer</summary>

The inner loop reads `A[i][k]` and updates `C[i][j]`, both down a column
with stride 8 KiB: two new lines per iteration, 2048 per inner loop.
This order and *kji*, which has the same inner loop, are the worst of the
six.

</details>

**Exercise 4.31.** Why would an ikj loop that runs `k` from `n − 1` down
to 0 give results that differ from ijk in the last bits?

<details><summary>Answer</summary>

Each `c[i][j]` would add its terms in the reverse order, and
floating-point addition is not associative. For the 64×64 matrices of
Example 4.22 the example program finds 3500 of 4096 entries differ, by
at most 5.3×10⁻¹⁵.

</details>

**Exercise 4.32.** A processor has a 48 KiB L1 data cache. What is the
largest b for which three b×b tiles of doubles fit? Would you use it?

<details><summary>Answer</summary>

`3·8·b² ≤ 49,152` gives `b ≤ 45`. In practice choose a multiple of the
SIMD width and line size that leaves room for other data, such as 32 or
40; 48 does not fit.

</details>

**Exercise 4.33.** What is the blocked intensity for `float` with
`b = 32`?

<details><summary>Answer</summary>

Flops stay `2b³`; bytes become `2b²·4 = 8b²`. So `I = b/4 = 8` flop/byte,
twice the double value, because each number is half the size.

</details>

### 4.4.2 Complex Matrices: The Pauli Algebra

Quantum mechanics is linear algebra over the complex numbers, which C99
built into the language. The Pauli matrices of spin-½ make an ideal test
case.

#### `<complex.h>` and `double complex`

`<complex.h>` (C11 §7.3) defines `complex` as a macro for the keyword
`_Complex` and `I` as the imaginary unit (§7.3.1p4), so `3.0 + 4.0 * I`
is a `double complex`. The functions `creal`, `cimag`, `cabs`, `conj` and
`cexp` work as in mathematics. Each complex type has the same
representation and alignment as an array of two elements of its real
type, real part first (§6.2.5p13), which is what makes C complex arrays
compatible with Fortran's `COMPLEX*16` and with FFT libraries.

**Example 4.25** (double complex in <complex.h>):

```text
--- Example 4.25: double complex in <complex.h>
z = 3 + 4i: creal 3, cimag 4, cabs 5, conj(z) = 3-4i
I * I = -1
sizeof(double complex) = 16 = 2 * sizeof(double); stored as {3, 4}
```

The program copies `z` into `double parts[2]` with `memcpy` to show the
layout without breaking the aliasing rules of [§6.4.2](06-structs-enums-unions.md#642-effective-type-and-strict-aliasing).

#### Exact Tests: `σ_x σ_y = iσ_z`

The Pauli matrices are

    σ_x = [[0, 1], [1, 0]],  σ_y = [[0, −i], [i, 0]],  σ_z = [[1, 0], [0, −1]].

They satisfy `σ_x² = σ_y² = σ_z² = 1`, `σ_x σ_y = iσ_z` (and cyclically
`σ_y σ_z = iσ_x`, `σ_z σ_x = iσ_y`), the commutator `[σ_x, σ_y] = σ_x σ_y
− σ_y σ_x = 2iσ_z` and the anticommutator `{σ_x, σ_y} = 0`. This is the
su(2) algebra of spin-½. The program multiplies them with a VLA function
in the style of [§4.3.1](#431-variable-length-array-parameters):

```c
static void cmatmul(size_t n, double complex a[n][n], double complex b[n][n],
                    double complex out[n][n]);
```

Every entry is in {0, ±1, ±i}, so every product and sum in these
multiplications is computed exactly in floating point. The test can
therefore demand exact equality, with no tolerance at all.

**Example 4.26** (The Pauli algebra, checked exactly):

```text
--- Example 4.26: The Pauli algebra, checked exactly
sx sy      = [[i, 0], [0, -i]]
sy sx      = [[-i, 0], [0, i]]
[sx, sy]   = [[2i, 0], [0, -2i]]
{sx, sy}   = [[0, 0], [0, 0]]
sx^2 = sy^2 = sz^2 = 1 exactly: yes
sx sy = i sz, sy sz = i sx, sz sx = i sy exactly: yes
[sx, sy] = 2i sz and {sx, sy} = 0 exactly: yes
```

A well-chosen test case has an exactly representable answer, so that any
difference at all is a bug rather than rounding. The same idea made the
integer tests of [§4.2.2](#422-testing-matrix-code) exact.

#### Exercises

**Exercise 4.34.** Show by hand that `σ_x σ_y σ_z = i·1`.

<details><summary>Answer</summary>

`σ_x σ_y = iσ_z`, so `σ_x σ_y σ_z = iσ_z² = i·1`. The example program
checks this exactly.

</details>

**Exercise 4.35.** Verify that `U = exp(−iθσ_z/2)` rotates spin
expectation values by θ about z: build U with `cexp` and check
`U σ_x U† = cos θ σ_x + sin θ σ_y`.

<details><summary>Answer</summary>

U is diagonal with entries `e^{−iθ/2}` and `e^{iθ/2}`, so `(U σ_x U†)_{01}
= e^{−iθ} = cos θ − i sin θ`, which is the (0, 1) entry of
`cos θ σ_x + sin θ σ_y`. The check is exact up to rounding in `cos`,
`sin` and `cexp`; at θ = 0.3 the example program finds a largest
difference of 1.1×10⁻¹⁶.

</details>

**Exercise 4.36.** Why may Example 4.26 test with `==` while Exercise 4.35 needs a tolerance?

<details><summary>Answer</summary>

The Pauli products involve only 0, ±1 and ±i, which are exact, and sums
of at most two of them. The rotation involves `cos 0.3` and `sin 0.3`,
which are rounded, so the two sides agree only to about one unit in the
last place.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat,
  2007.
- K. Goto and R. A. van de Geijn, *Anatomy of high-performance matrix
  multiplication*, ACM Transactions on Mathematical Software, 2008.
- S. Williams, A. Waterman and D. Patterson, *Roofline: an insightful
  visual performance model for multicore architectures*, Communications
  of the ACM, 2009.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns
  Hopkins University Press, 2013.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 2nd ed.,
  Addison-Wesley, 2011.
