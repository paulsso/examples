# Chapter 11 — Bit Manipulation

Every value in a C program is, in the end, a row of bits. Most of the time
the language lets you forget that: you add integers, compare doubles and
index arrays without thinking about the switches underneath. This chapter
is about the times you cannot forget. A device driver sets bit 3 of a
control register to start a transfer and polls bit 7 to learn that it has
finished. A file system stores the permissions of a file as nine bits. A
graphics library packs a colour into sixteen bits. A Fourier transform
reorders its input by reading each index backwards in binary. In each case
the program manipulates bits directly, with the operators `&`, `|`, `^`,
`~`, `<<` and `>>`.

These operators are easy to misuse. Their semantics are tied to the
*representation* of integers, and the standard leaves several corners
undefined: shifting a 32-bit value by 32, or shifting a 1 into the sign bit
of an `int`. The course's rule is worth adopting for life: **bit work
happens on unsigned types**. The first sub chapter explains why, rule by rule, with the section numbers of the C11
standard (ISO/IEC 9899:2011). The second builds the course's four single-bit
functions (`set_bit`, `clear_bit`, `toggle_bit`, `test_bit`) and grows them
into flag sets, packed fields and byte-level encodings. The third is a
small catalogue of classic tricks that follow from two's-complement
arithmetic: clearing and isolating the lowest set bit, counting bits three
ways, and Gray codes. The fourth uses bit reversal to build the fast
Fourier transform, one of the most important algorithms in scientific
computing, and checks it against the slow definition.

After this chapter you can predict the type and value of any bitwise
expression, avoid every undefined shift, pack and unpack fields portably,
implement popcount, Gray codes and a Fenwick tree, and explain where the
bit-reversal permutation of the FFT comes from. The chapter draws on the
integer types and conversions of
[Chapter 1](01-fundamentals.md#121-the-integer-types), the layout and
aliasing rules of [Chapter 6](06-structs-enums-unions.md#622-the-layout-rules)
and the binary formats of
[Chapter 10](10-file-io.md#1042-an-explicit-wire-format). Every output comes from the example program `ch11.c`, built by
GCC 13 on x86-64 Linux (LP64: `int` and `unsigned` are 32 bits); where a
result depends on that platform, the text says so.

## 11.1 Bits, Words and the Bitwise Operators

This sub chapter builds a precise picture of which bits a value has and
what the operators do to them: binary, hexadecimal and the two
representations of integers; the bitwise logical operators and the type
rules that silently change their operands; and the shifts, with the exact
list of those the standard leaves undefined.

### 11.1.1 Binary, Hexadecimal and Two's Complement

An integer object of `N` bits holds one of `2ᴺ` patterns. Which number a
pattern stands for depends on the type: unsigned types read it as a plain
sum of powers of two, and signed types (on every machine you will meet)
read it in two's complement.

#### Place Value and Hexadecimal

Number the bits of a word from 0 at the right. Bit `i` has *place value*
`2ⁱ`, so an unsigned pattern `b_{N−1} … b₁ b₀` stands for

    v = Σ bᵢ · 2ⁱ,   i = 0 … N−1.

Bit 0 is the *least significant bit* (LSB) and bit `N−1` the *most
significant bit* (MSB): positional notation, as in decimal, with base 2.

Long rows of ones and zeros are hard to read, so programmers write bit
patterns in *hexadecimal* (base 16). Each hex digit stands for exactly four
bits, a *nibble*: `0` is `0000`, `9` is `1001`, `A` is `1010` and `F` is
`1111`. Converting is therefore a matter of grouping: split the binary
pattern into fours from the right and replace each group by its digit. C
writes hexadecimal constants with the prefix `0x` and octal constants with
a leading `0` (C11 §6.4.4.1), so `010 == 8`, a classic trap. C11 has no binary
constants; `0b1011` is a GCC extension that C23 adopted. Hex is shorthand
for binary: a mask such as `0x0F0F0F0F` shows its pattern (four zeros, four
ones, repeated) where its decimal form `252645135` hides it. The example
program prints binary with the course's `print_binary` and a variant that
puts a space between nibbles.

**Example 11.1** (place value and hexadecimal). Expand `0xABCD` by place
value: `10·16³ + 11·16² + 12·16 + 13 = 40960 + 2816 + 192 + 13 = 43981`.
Grouped in nibbles the bits read `1010 1011 1100 1101`, that is `A B C D`.
The byte `0xB5` is `128 + 32 + 16 + 4 + 1 = 181`.

```text
--- Example 11.1: place value and hexadecimal
0xABCD = 43981 = 1010 1011 1100 1101
0xB5 = 181 = 1011 0101
```

#### Unsigned Arithmetic Is Arithmetic Modulo 2ᴺ

An unsigned integer type of width `N` holds exactly the values
`0 … 2ᴺ − 1`. The header `<limits.h>` gives the largest as `UINT_MAX`,
and `CHAR_BIT` (8 on every current machine) gives the number of bits in a
byte, so `sizeof(unsigned) * CHAR_BIT` is the width (C11 §5.2.4.2.1). The crucial
rule, met in [§1.3.3](01-fundamentals.md#133-overflow), is §6.2.5p9: *a computation involving unsigned operands can never
overflow*, because a result that cannot be represented is reduced modulo
`2ᴺ`. `UINT_MAX + 1u` is 0, and `0u − 1u` is `UINT_MAX`.

A car's odometer is the standard picture. A five-digit odometer counts
`99998, 99999, 00000`: it does not stop or break, it wraps. Unsigned
arithmetic is an odometer with `N` binary digits. Conversions obey the same
rule (C11 §6.3.1.3p2): converting any integer value to an unsigned type adds or
subtracts multiples of `2ᴺ` until it fits, which for a two's-complement
machine means simply keeping the low `N` bits. So `(unsigned char)300` is
`300 − 256 = 44`.

This is why the course does bit work on unsigned types: every operation
has a defined result, exactly what the hardware's adder produces. Python's
integers are unbounded, so to imitate C there you must write
`(0 − 1) & 0xFFFFFFFF`; C does the masking for you.

**Example 11.2** (unsigned arithmetic wraps modulo 2ᴺ). On LP64 `unsigned`
is 32 bits, so `UINT_MAX = 2³² − 1 = 4294967295`. Subtracting 5 from 3 gives
`3 − 5 + 2³² = 4294967294`.

```text
--- Example 11.2: unsigned arithmetic wraps modulo 2^N
width of unsigned  = 32 bits
UINT_MAX           = 4294967295
UINT_MAX + 1u      = 0
0u - 1u            = 4294967295
3u - 5u            = 4294967294
(unsigned char)300 = 44
```

#### Two's Complement and the Identity −x = ~x + 1

Signed integers need a way to encode negative numbers. C11 allows three
(C11 §6.2.6.2p2): sign and magnitude, ones' complement, and two's complement.
Essentially every machine in use today uses *two's complement*, and C23
finally requires it. In two's complement the MSB has place value `−2^{N−1}`
instead of `+2^{N−1}`:

    v = −b_{N−1} · 2^{N−1} + Σ bᵢ · 2ⁱ,   i = 0 … N−2.

So the 32-bit pattern `0xFFFFFFFB` means `−5` as `int` and `2³² − 5` as
`unsigned`: two's complement is the odometer with the top half of the dial
relabelled as negative.

The identity that drives the tricks of
[§11.3](#113-twos-complement-identities-and-counting-bits) follows. The
bitwise complement `~x` flips every bit, so `x + ~x` is all ones, which is
`2ᴺ − 1`. Hence `x + (~x + 1) = 2ᴺ ≡ 0` and

    −x ≡ ~x + 1   (mod 2ᴺ).

To negate, flip every bit and add one. For unsigned `x`, C computes `−x`
modulo `2ᴺ` like everything else, so the identity holds exactly in C; the
standard also defines `~E` for an unsigned type as its maximum value minus
`E` (C11 §6.5.3.3p4).

One value is special. The most negative `int`, `INT_MIN = −2³¹`, has
pattern `0x80000000`, and negating that pattern gives the same pattern
back: `~0x80000000 + 1 = 0x7FFFFFFF + 1 = 0x80000000`. There is no `+2³¹`
in a 32-bit `int`, so `−INT_MIN` as a *signed* operation overflows, which is
undefined behaviour (C11 §6.5p5). In unsigned arithmetic the same computation is
harmless and simply returns `0x80000000`.

**Example 11.3** (two's complement: −x == ~x + 1). Four values, the last
one the pattern of `INT_MIN`. The program computes `~x + 1` and `0u − x`
and checks that they agree and that `x + (~x + 1)` is 0.

```text
--- Example 11.3: two's complement: -x == ~x + 1
x = 0x00000001   ~x = 0xFFFFFFFE   ~x + 1 = 0xFFFFFFFF   -x = 0xFFFFFFFF
x = 0x00000005   ~x = 0xFFFFFFFA   ~x + 1 = 0xFFFFFFFB   -x = 0xFFFFFFFB
x = 0x00000058   ~x = 0xFFFFFFA7   ~x + 1 = 0xFFFFFFA8   -x = 0xFFFFFFA8
x = 0x80000000   ~x = 0x7FFFFFFF   ~x + 1 = 0x80000000   -x = 0x80000000
(unsigned)-5 = 0xFFFFFFFB = 4294967291
INT_MIN = -2147483648 = 0x80000000
```

The conversion `(unsigned)−5` is defined by C11 §6.3.1.3p2. The reverse
conversion, an out-of-range unsigned value to `int`, is
*implementation-defined* (§6.3.1.3p3); GCC documents that it reduces modulo
`2ᴺ`, so `(int)0xFFFFFFFBu` is `−5` on the book's platform.

#### Exercises

**Exercise 11.1.** Write 200 in binary and in hexadecimal, and write the
hex constant `0x2F` in decimal. Why is `0200` in a C program not equal to
200?

<details><summary>Answer</summary>

`200 = 128 + 64 + 8 = 1100 1000₂ = 0xC8`. `0x2F = 2·16 + 15 = 47`. A
constant with a leading 0 is octal (C11 §6.4.4.1), so `0200` is
`2·64 = 128`.

</details>

**Exercise 11.2.** Predict `(unsigned char)−1` and `(unsigned short)70000`
on the book's platform, where `unsigned short` is 16 bits.

<details><summary>Answer</summary>

Conversion to an unsigned type reduces modulo `2ᴺ` (C11 §6.3.1.3p2).
`−1 + 256 = 255`, and `70000 − 65536 = 4464`.

</details>

**Exercise 11.3.** Show that `~x + 1` gives the right answer for `x = 0`.
Then explain in one sentence why `INT_MIN` is the only `int` with no
negation.

<details><summary>Answer</summary>

`~0u = UINT_MAX`, and `UINT_MAX + 1u` wraps to 0, so `−0 = 0` as it should.
A 32-bit two's-complement `int` has `2³¹` negative values but only `2³¹ − 1`
positive ones (zero takes one of the non-negative patterns), so the most
negative value `−2³¹` has no positive partner.

</details>

### 11.1.2 The Bitwise Operators

C has four bitwise logical operators: `&` (AND, C11 §6.5.10), `|` (inclusive OR,
§6.5.12), `^` (exclusive OR, §6.5.11) and the unary `~` (complement,
§6.5.3.3). They act on each bit position independently, which makes them
simple to state and surprisingly easy to misuse, because of the types C
gives their operands and the precedence it gives the operators.

#### AND, OR, XOR and NOT

For two bits `a` and `b`, AND is 1 only if both are 1, OR is 1 if either
is, XOR is 1 if exactly one is, and NOT flips a single bit:

| a | b | a & b | a \| b | a ^ b | ~a |
|---|---|---|---|---|---|
| 0 | 0 | 0 | 0 | 0 | 1 |
| 0 | 1 | 0 | 1 | 1 | 1 |
| 1 | 0 | 0 | 1 | 1 | 0 |
| 1 | 1 | 1 | 1 | 0 | 0 |

The operators apply this table to all 32 positions at once. Think of each
as a verb. AND with a mask *keeps* the bits where the mask has ones and clears
the rest; it is a stencil laid over the word. OR with a mask *forces* bits
to 1. XOR with a mask *flips* the bits where the mask has ones. NOT flips
everything.

Do not confuse them with the logical operators `&&`, `||` and `!`, which
treat a whole operand as true or false and short-circuit: `6 & 1` is 0 but
`6 && 1` is 1. Python spells those `and`, `or`, `not`; in C one character
separates them.

XOR satisfies `a ^ a = 0` and `a ^ 0 = a`, so it is its own inverse,
`(a ^ b) ^ b = a`: the basis of toggling, parity and checksums. And since
XOR is addition without carries and AND marks the carries,
`a + b = (a ^ b) + 2(a & b)`, from which `(a & b) + (a | b) = a + b`.

**Example 11.4** (AND, OR, XOR and NOT on four bits). Take `a = 1100₂ = 12`
and `b = 1010₂ = 10`, the two columns of the table above written as words.
`~a` is a 32-bit value, so the example masks it with `0xF` to show only the
four bits of interest.

```text
--- Example 11.4: AND, OR, XOR and NOT on four bits
a       = 1100 (12)
b       = 1010 (10)
a & b   = 1000 (8)
a | b   = 1110 (14)
a ^ b   = 0110 (6)
~a & 0xF= 0011 (3)
a ^ b ^ b = 12, a ^ a = 0
```

The program also checks `(a & b) + (a | b) = 8 + 14 = 22 = a + b`.

#### Integer Promotions and the Usual Arithmetic Conversions

Before any arithmetic or bitwise operator acts, C converts its operands, by
the two rules of
[§1.3.2](01-fundamentals.md#132-promotions-and-the-usual-arithmetic-conversions). The *integer promotions* (C11 §6.3.1.1p2) convert any type
narrower than `int` (`char`, `short`, `uint8_t`, `uint16_t`, bit-fields)
to `int` if `int` can represent all its values, which on the book's
platform it always can. Then the *usual arithmetic conversions*
(§6.3.1.8) bring the two operands of a binary operator to a common type; if
one is `unsigned` and the other `int`, the `int` is converted to `unsigned`.

The promotions surprise people in bit manipulation, because a byte stops
being a byte the moment you touch it. Applying `~` to the `uint8_t` value
`0x0F` does not give `0xF0`. The operand is first promoted to the `int`
`15`, whose 32-bit pattern is `0x0000000F`; complementing that gives
`0xFFFFFFF0`, which as an `int` is `−16`. Comparing it with `0xF0` (that is,
240) is false. The fix is to convert back to the narrow type before using
the result, `(uint8_t)~c`, or to do the work in a wide unsigned type from
the start.

The same promotion makes a quieter bug in shifts. With `uint8_t h = 0x80`,
the expression `h << 24` promotes `h` to `int` and computes `128 · 2²⁴ =
2³¹`, which is not representable in `int`: undefined behaviour, even though
every type the programmer wrote was unsigned. Writing `(uint32_t)h << 24`
widens first, and the shift happens in an unsigned 32-bit type.

In short, C never computes in `char` or `short`: they are storage formats
that every expression unpacks to `int`. GCC's `-Wsign-compare` (in
`-Wextra`) warns about a "comparison of promoted bitwise complement of an
unsigned value with constant", but not when the complement is stored in a
variable first.

**Example 11.5** (integer promotion turns ~ on a byte into a negative int).
The program stores `~c` in an `int` and checks that it equals `−16`, that
`sizeof(~c) == sizeof(int)`, and that only the converted value compares
equal to `0xF0`.

```text
--- Example 11.5: integer promotion turns ~ on a byte into a negative int
c = 0x0F; ~c = -16 (an int); (uint8_t)~c = 0xF0 = 240
~c == 0xF0 is false; (uint8_t)~c == 0xF0 is true
(uint32_t)h << 24 = 0x80000000
```

The wide-first shift gives the intended `0x80000000` without ever forming
an out-of-range `int`.

#### Precedence Traps

The bitwise operators bind more loosely than the comparisons, a relic of
early C, where `&` and `|` also served as logical operators; Ritchie (1993)
later wrote that the precedence should have been changed. The consequence is that

```c
if (flags & 1 == 0)        /* parses as flags & (1 == 0), i.e. flags & 0 */
```

is always false, whatever `flags` holds. The shift operators, in turn, bind
more loosely than `+` and `−`, so `1u << 2 + 1` means `1u << 3`. From
highest to lowest the relevant part of the ladder is: unary `~`; `*` `/`
`%`; `+` `−`; `<<` `>>`; `<` `<=` `>` `>=`; `==` `!=`; `&`; `^`; `|`; `&&`;
`||`. The practical rule: **always parenthesize a bitwise subexpression**
next to a comparison or arithmetic operator. GCC's `-Wparentheses` (in
`-Wall`) warns about both traps.

**Example 11.6** (precedence: & binds looser than ==). With `flags = 6`
(even), the intended test `(flags & 1) == 0` is true. The program writes
both parses with explicit parentheses, which keeps it warning-free.

```text
--- Example 11.6: precedence: & binds looser than ==
flags & (1 == 0)   = 0   (how 'flags & 1 == 0' parses)
(flags & 1) == 0   = 1   (what was meant)
1u << (2 + 1)      = 8   (how '1u << 2 + 1' parses)
(1u << 2) + 1      = 5
```

#### Exercises

**Exercise 11.4.** Compute `0x5A & 0x3C`, `0x5A | 0x3C` and `0x5A ^ 0x3C`
by hand, writing both operands in binary first.

<details><summary>Answer</summary>

`0x5A = 0101 1010`, `0x3C = 0011 1100`. AND: `0001 1000 = 0x18`. OR:
`0111 1110 = 0x7E`. XOR: `0110 0110 = 0x66`. Check: `0x18 + 0x7E =
0x96 = 0x5A + 0x3C`.

</details>

**Exercise 11.5.** `unsigned char uc = 0xFF;` What are the type and value of
`~uc`, and is `~uc == 0` true?

<details><summary>Answer</summary>

`uc` is promoted to the `int` 255, so `~uc` is the `int` with pattern
`0xFFFFFF00`, that is `−256`. It is never 0, so the comparison is false;
`(unsigned char)~uc == 0` is true.

</details>

**Exercise 11.6.** The "XOR swap" `*a ^= *b; *b ^= *a; *a ^= *b;` exchanges
two integers without a temporary. What happens if `a` and `b` point to the
same object holding 3?

<details><summary>Answer</summary>

The first statement computes `3 ^ 3 = 0` into the one object; the rest
leave it 0. The value is destroyed. A temporary variable is also faster on
modern processors, which is why the trick is a curiosity, not a technique.

</details>

### 11.1.3 Shifts and the Rules of §6.5.7

The shift operators build the mask for "bit `n`", and they are where most
of the undefined behaviour in bit manipulation lives. Every one of the five
short paragraphs of C11 §6.5.7 matters.

#### Left and Right Shift as Multiplication and Division

`E1 << E2` moves the bits of `E1` left by `E2` positions and fills the
vacated low bits with zeros. For an unsigned `E1` the result is
`E1 · 2^{E2}` reduced modulo `2ᴺ` (C11 §6.5.7p4): bits pushed past the top are
lost, exactly like digits off the left of the odometer. `E1 >> E2` moves the
bits right; for an unsigned `E1` (or a signed one with a non-negative
value) the result is the integral part of `E1 / 2^{E2}` (§6.5.7p5). Bits
pushed past the bottom are lost.

In decimal, appending a zero multiplies by ten and erasing the last digit
divides by ten; shifting is the same in base 2. So `1u << n` is `2ⁿ`, a
single one in position `n`: the mask for bit `n`.

Both operands undergo the integer promotions *separately*, and the type of
the result is the promoted type of the left operand (C11 §6.5.7p3). The usual
arithmetic conversions do *not* apply. So `1u << 3L` is `unsigned`, and
`(uint8_t)1 << 8` is the `int` 256, not a `uint8_t` that overflowed to 0.

Compilers turn division by a constant power of two into a shift
themselves, so write `/ 4` for arithmetic and `>> 2` for moving bits.

**Example 11.7** (shifts multiply and divide by powers of two). The first
two lines are the course's own `demo_bits` checks. `37 >> 2` discards the
remainder 1 of `37 / 4`. `3u << 30` keeps both ones, while `3u << 31` loses
the upper one: `3 · 2³¹ mod 2³² = 2³¹`.

```text
--- Example 11.7: shifts multiply and divide by powers of two
1u << 4      = 16
256u >> 3    = 32
37u >> 2     = 9   (37 / 4 = 9)
3u << 30     = 3221225472 = 0xC0000000
3u << 31     = 2147483648 = 0x80000000   (the top 1 fell off)
```

#### Undefined Shift Counts

Paragraph 3 of C11 §6.5.7 contains the rule that bites hardest: *if the value
of the right operand is negative or is greater than or equal to the width
of the promoted left operand, the behaviour is undefined*. For a 32-bit
`unsigned`, `1u << 32` and `x >> 32` are undefined, and so is
`x << −1`. The course's `set_bit(v, 32)` is therefore undefined for any `v`.

One expects `1u << 32` to be 0. The hardware disagrees: x86 shift
instructions use only the low five bits of the count, so a count of 32
acts as 0 and gives 1, while 32-bit ARM uses more bits and gives 0. The
standard leaves the case undefined so that each compiler can emit the
native instruction, and undefined means more than "one of those two
answers": a compiler that can prove a count is at least 32 may assume that
path is never taken.

UBSan ([§7.2.3](07-dynamic-memory.md#723-sanitizers-and-valgrind)) reports such a
shift at run time as a shift exponent too large for the 32-bit type, and
the course's build stops there.

When a shift count can reach the width, test it explicitly, or widen the
type so that the count is in range:

```c
static uint32_t safe_shl32(uint32_t x, unsigned n)
{
    return n < 32 ? x << n : 0;   /* define the out-of-range case yourself */
}
```

**Example 11.8** (a shift that is defined for every count). The program
never executes `1u << 32`. It calls the guarded shift, shifts a 64-bit
constant instead, and computes `1u << (32 & 31)` to show what the x86
instruction does with a count of 32 once its five-bit masking is applied.

```text
--- Example 11.8: a shift that is defined for every count
safe_shl32(1, 31) = 2147483648
safe_shl32(1, 32) = 0
1ull << 32        = 4294967296
1u << (32 & 31)   = 1   (what x86 SHL computes for a count of 32)
```

#### Shifting Signed Values

For signed types the rules are stricter. A left shift `E1 << E2` with signed
`E1` is defined only if `E1` is non-negative and `E1 · 2^{E2}` is
representable in the result type (C11 §6.5.7p4); otherwise the behaviour is
undefined. Two cases follow. THEORY.md's summary names the first,
`−1 << 1`, undefined because the operand is negative, but omits the
second: `1 << 31` with a 32-bit `int` is undefined too, because `2³¹`
does not fit. The latter is one of the most
common latent bugs in C code that builds masks for bit 31. C23 makes two's
complement mandatory but keeps both cases undefined. GCC's manual promises
not to exploit the latitude for signed `<<`, but UBSan still reports both,
and other compilers make no such promise.

A right shift of a negative value is not undefined but
*implementation-defined* (C11 §6.5.7p5): the implementation must document what
it does. GCC, Clang and MSVC all perform an *arithmetic shift*, copying the
sign bit into the vacated positions, so `−7 >> 1` is `−4`. Note that this is
`floor(−3.5)`, whereas the division `−7 / 2` truncates toward zero
(§6.5.5p6) and gives `−3`. Replacing a signed division by a shift is
therefore wrong for negative numbers, even on machines that shift
arithmetically. Converted to `unsigned` first, the same bits shift
*logically*, with zeros coming in at the top.

**Example 11.9** (shifting signed values). Only the defined and
implementation-defined cases run; `−4` is checked against
`floor(−7.0 / 2.0)`.

```text
--- Example 11.9: shifting signed values
7 >> 1             = 3
-7 >> 1            = -4   (implementation-defined; GCC shifts arithmetically)
-7 / 2             = -3   (division truncates toward zero)
(unsigned)-7 >> 1  = 2147483644
1 << 30            = 1073741824   (fine: 2^30 fits in int)
```

#### Exercises

**Exercise 11.7.** Predict `5u << 3`, `100u >> 3` and `0xFFFFFFFFu << 4`.

<details><summary>Answer</summary>

`5 · 8 = 40`; `100 / 8 = 12` (remainder 4 discarded); the last loses the
top four ones and gains four zeros at the bottom, `0xFFFFFFF0`.

</details>

**Exercise 11.8.** On the book's platform, which of these are undefined:
`1u << 31`, `1 << 31`, `1u << 32`, `x >> −1`, `(uint8_t)1 << 8`?

<details><summary>Answer</summary>

`1u << 31` is defined (`2³¹` as `unsigned`). `1 << 31` is undefined: the
result is not representable in `int`. `1u << 32` and `x >> −1` are
undefined by C11 §6.5.7p3. `(uint8_t)1 << 8` is defined: the left operand is
promoted to `int`, so the width is 32 and the result is the `int` 256.

</details>

**Exercise 11.9.** Write `int floor_shr(int x, unsigned k)` that returns
`floor(x / 2ᵏ)` for every `x` and every `k < 31` without ever right-shifting
a negative value. Hint: for negative `x`, `~x = −x − 1` is non-negative.

<details><summary>Answer</summary>

```c
static int floor_shr(int x, unsigned k)
{
    return x < 0 ? ~(~x >> k) : x >> k;
}
```

For `x < 0`, `~x = −x − 1 ≥ 0`, and `~(m) = −m − 1`, so the result is
`−floor((−x − 1)/2ᵏ) − 1`, which equals `floor(x/2ᵏ)`. For `x = −7, k = 1`:
`~x = 6`, `6 >> 1 = 3`, `~3 = −4`. The program checks it against `floor`
for all `x` in `[−1000, 1000]` and `k < 8`, and at `INT_MIN`.

</details>

## 11.2 Masks, Fields and Bytes

This sub chapter starts from the four single-bit functions of `main.c`,
then generalizes to groups of bits (flag sets and packed fields) and to
whole bytes, where byte order appears.

### 11.2.1 The Four Single-Bit Operations

Every operation on one bit combines a *mask*, a word with a single 1 at
position `n`, with one of the bitwise operators. The course builds all four
in one line each.

#### Set, Clear, Toggle and Test

Here are the functions exactly as they appear in `main.c`:

```c
static unsigned set_bit(unsigned value, unsigned n)    { return value | (1u << n); }
static unsigned clear_bit(unsigned value, unsigned n)  { return value & ~(1u << n); }
static unsigned toggle_bit(unsigned value, unsigned n) { return value ^ (1u << n); }
static bool     test_bit(unsigned value, unsigned n)   { return (value >> n) & 1u; }
```

Read them with the verbs of [§11.1.2](#1112-the-bitwise-operators). OR with the mask *forces* bit `n` to
1 and leaves the others alone (`x | 0 = x`). AND with the *inverted* mask
`~(1u << n)`, a 0 at position `n` and ones elsewhere, forces bit `n` to 0
(`x & 1 = x`). XOR with the mask *flips* bit `n`. Shifting right by `n`
brings bit `n` to position 0, and `& 1u` discards everything above it.

Picture a bank of light switches: `set_bit` presses switch `n` up,
`clear_bit` presses it down, `toggle_bit` flips it, `test_bit` looks
without touching, and no other switch moves. Python accepts the same
expressions; the difference is that C's word has a fixed width, so `n` must
stay below 32.

Three details matter. The literal is `1u`, not `1`, because `1 << 31` is
undefined ([§11.1.3](#1113-shifts-and-the-rules-of-657)). The parentheses in `~(1u << n)` matter: `~1u << n`
complements first, giving a mask with `n + 1` zeros (Exercise 11.10). And
the functions return new values rather than modifying anything; production
code usually writes the compound forms `v |= 1u << 3`, `v &= ~(1u << 3)`
and `v ^= 1u << 3`.

**Example 11.10** (demo_bits: set, clear, toggle, test). The course's
`demo_bits()` starts from 0, sets bits 1, 3 and 5, clears bit 3, toggles
bit 7, then tests bits 5 and 6. By place value the values should be
`2 + 8 + 32 = 42`, then `42 − 8 = 34`, then `34 + 128 = 162`. The example
calls the course's function and prints its output unchanged:

```text
--- Example 11.10: demo_bits: set, clear, toggle, test
start          : 00000000 (0)
set bits 1,3,5 : 00101010 (42)
clear bit 3    : 00100010 (34)
toggle bit 7   : 10100010 (162)
bit 5 is set, bit 6 is clear
count_set_bits(0xFF) = 8
is_power_of_two(64) = true, is_power_of_two(72) = false
1u << 4 = 16, 256u >> 3 = 32
0xABCD & 0xFF = 0xCD (low byte)
```

The program checks each value against the place-value sum, and that
toggling twice restores a word. The last lines preview [§11.3.1](#1131-the-lowest-set-bit) and
[§11.3.2](#1132-population-count-three-ways).

#### Printing Binary and Counting Down Safely

`print_binary` tests each bit from the most significant down to bit 0:

```c
static void print_binary(unsigned value, unsigned bits)
{
    for (unsigned i = bits; i-- > 0; ) {
        putchar(test_bit(value, i) ? '1' : '0');
    }
}
```

The loop header is an idiom worth learning, because the obvious version is
an infinite loop:

```c
for (unsigned i = bits - 1; i >= 0; i--)   /* BUG: i >= 0 is always true */
```

An unsigned `i` is never negative: at 0 it wraps to `UINT_MAX`, the
condition stays true, and `test_bit` shifts by an undefined amount. GCC's
`-Wtype-limits` (in `-Wextra`) flags the comparison. The idiom `i-- > 0`
compares the *old* value with 0 and hands the body the decremented one:
with `bits = 8` the body sees `7, 6, …, 0`, and the final wrap is never
used. With `bits = 0` the body never runs, whereas `bits − 1` would
already have wrapped.

**Example 11.11** (counting down with an unsigned index).

```text
--- Example 11.11: counting down with an unsigned index
print_binary(5, 3)       -> 101
print_binary(0xABCD, 16) -> 1010101111001101
indices visited for bits = 8: 7 6 5 4 3 2 1 0
loop body runs for bits = 0: 0 times
```

#### Exercises

**Exercise 11.10.** A programmer writes `v & ~1u << n` to clear bit `n`.
What mask does this use for `n = 3`, and which bits does it clear?

<details><summary>Answer</summary>

Unary `~` binds tighter than `<<`, so the mask is `(~1u) << 3 =
0xFFFFFFFE << 3 = 0xFFFFFFF0`. It clears bits 0 to 3, not just bit 3. The
correct mask `~(1u << 3)` is `0xFFFFFFF7`.

</details>

**Exercise 11.11.** Write a branch-free `assign_bit(v, n, b)` that sets bit
`n` of `v` to `b` (0 or 1).

<details><summary>Answer</summary>

Clear the bit, then OR in the new value: `(v & ~(1u << n)) | ((unsigned)b
<< n)`. The program checks it against `set_bit`/`clear_bit` for all 8-bit
`v`, all `n < 8` and both `b`.

</details>

**Exercise 11.12.** A variant of `test_bit` returns
`(unsigned char)(value & (1u << n))`. For which `n` does it give the wrong
answer, and why does the course's `bool` version not have this problem?

<details><summary>Answer</summary>

For `n ≥ 8` the masked value is a multiple of 256, and conversion to
`unsigned char` keeps only its low 8 bits, which are 0. So the variant
reports every bit from 8 upward as clear. Conversion to `bool` is defined
as "compare with 0" (C11 §6.3.1.2), so any nonzero value becomes 1.

</details>

### 11.2.2 Flags and Packed Fields

Systems code packs many yes/no answers and small numbers into one word:
a set of options, a status register, a pixel. This section shows three
designs and when to use each.

#### Flag Sets

A *flag set* gives each option its own bit and stores the whole set in one
unsigned integer, as the enum flags of
[§6.3.2](06-structs-enums-unions.md#632-enums-in-practice-switches-states-and-flags)
did. Unix file permissions are the classic case: nine bits,
read/write/execute for the owner, the group and everyone else, from bit 8
down to bit 0. Octal notation suits them perfectly, because each octal
digit is three bits: `0755` is `111 101 101₂`, or `rwxr-xr-x`.

The operations on the set are the single-bit operations applied with a
named mask:

```c
enum {
    FLAG_VERBOSE = 1u << 0,
    FLAG_DRY_RUN = 1u << 1,
    FLAG_FORCE   = 1u << 2,
};
unsigned opts = FLAG_VERBOSE | FLAG_FORCE;   /* union of two flags     */
if (opts & FLAG_FORCE) { /* ... */ }         /* membership test        */
opts &= ~FLAG_VERBOSE;                       /* remove one flag        */
```

A flag set is a set of small integers: `|` is union, `&` intersection,
`& ~` difference, `opts & FLAG` membership. Compared with a struct of
`bool` members it is smaller, travels as one number, and can test several
flags at once: `(opts & (A | B)) == (A | B)`. The price is type safety:
any `unsigned` is accepted. POSIX's `open` takes its flags this way
(`O_WRONLY | O_CREAT | O_TRUNC`).

**Example 11.12** (Unix permission bits as a flag set). The program
renders the nine bits as the familiar string, grants write permission to
others with `| 0002`, removes every execute bit with `& ~0111`, and tests
two single permissions.

```text
--- Example 11.12: Unix permission bits as a flag set
mode 0755 = 493 = rwxr-xr-x
mode | 0002   -> 0757 rwxr-xrwx   (others may write)
mode & ~0111  -> 0644 rw-r--r--   (nobody may execute)
owner may write: yes; group may write: no
```

The decimal value `493 = 7·64 + 5·8 + 5` shows why nobody writes
permissions in decimal.

#### Packed Fields

A *field* is a group of adjacent bits that holds a small number. The
16-bit RGB565 pixel format, common in embedded displays, stores red in bits
11 to 15 (five bits), green in bits 5 to 10 (six bits, because the eye is
most sensitive to green) and blue in bits 0 to 4. Two general functions
read and write a field of `width` bits at position `pos`:

```c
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
```

`(1u << width) − 1` is a run of `width` ones, as `10³ − 1 = 999`; the
special case avoids the undefined `1u << 32`. Getting a field is "shift
down, then stencil"; setting one is "clear the slot, then OR in the
contents", and the final `& m` keeps a too-large `f` out of the
neighbouring fields. The exact-width types of `<stdint.h>` (C11 §7.20) make
every mask's width explicit.

**Example 11.13** (packing a colour into RGB565). The 8-bit components
`(255, 128, 64)` are scaled down by dropping low bits: `255 >> 3 = 31`,
`128 >> 2 = 32`, `64 >> 3 = 8`. The packed word is
`31·2¹¹ + 32·2⁵ + 8 = 63488 + 1024 + 8 = 64520 = 0xFC08`.

```text
--- Example 11.13: packing a colour into RGB565
rgb(255, 128, 64) -> r5 = 31, g6 = 32, b5 = 8
packed = 0xFC08 = 1111 1100 0000 1000
fields back: r = 31, g = 32, b = 8
set green to 63 -> 0xFFE8
```

The binary row shows the fields `11111`, `100000`, `01000`. Setting green
to 63 changes only bits 5 to 10.

#### Bit-Fields in Structures

C offers a built-in alternative: *bit-field* members of a struct, declared
with a width after a colon (C11 §6.7.2.1):

```c
struct Rgb565Bits {
    unsigned r : 5;
    unsigned g : 6;
    unsigned b : 5;
};
```

The compiler then generates the shifts and masks itself. That is fine for
data that never leaves the program, and wrong whenever exact bit positions
matter: the order of allocation within a unit (from the high or the low
end), the unit's size, and whether a field may straddle two units are all
implementation-defined (C11 §6.7.2.1p11). Whether a plain `int` bit-field is signed is also
implementation-defined (§6.7.2p5), which is one more reason to declare them
`unsigned`. And a bit-field has no address: `&s.g` is a constraint
violation (§6.5.3.2p1), because the smallest addressable unit is a byte.

As with struct padding in
[§6.2.2](06-structs-enums-unions.md#622-the-layout-rules), the standard fixes what the program
means, not how the object looks in memory. Registers and file formats care
about the latter, so drivers use explicit masks like `field_get`.

**Example 11.14** (the same colour as a struct with bit-fields). The
program fills the struct with the same components and copies its bytes into
a `uint32_t`. The output is specific to GCC on x86-64, whose ABI allocates
bit-fields from the least significant bit.

```text
--- Example 11.14: the same colour as a struct with bit-fields
sizeof(struct Rgb565Bits) = 4
bytes as a little-endian word: 0x0000441F
r sits in bits 0-4, g in 5-10, b in 11-15: 0x441F
```

The struct occupies 4 bytes, not 2, and red sits at the *bottom*, where
RGB565 puts blue: `0x441F`, not `0xFC08`. A display fed these bytes would
show a different colour.

#### Exercises

**Exercise 11.13.** Write the permission string for mode `0640`.

<details><summary>Answer</summary>

`6 = 110` (`rw-`), `4 = 100` (`r--`), `0 = 000` (`---`): `rw-r-----`.

</details>

**Exercise 11.14.** Extract the red and green fields of the RGB565 words
`0x07E0` and `0xF800`.

<details><summary>Answer</summary>

`0x07E0 = 0000 0111 1110 0000`: red `0`, green `(0x07E0 >> 5) & 0x3F =
63`. `0xF800`: red `0xF800 >> 11 = 31`, green 0. These are pure green and
pure red at full intensity.

</details>

**Exercise 11.15.** Give two reasons why a driver for a memory-mapped
device register should not describe the register with a struct of
bit-fields.

<details><summary>Answer</summary>

The bit order within the allocation unit and the unit size are
implementation-defined (C11 §6.7.2.1p11), so the fields may not land on the
hardware's bits, and may move with a different compiler or ABI. Also, the
compiler chooses the width of the loads and stores it generates for a
bit-field access, and many devices require accesses of one exact width;
explicit reads, masks and writes of a `volatile uint32_t` control both.

</details>

### 11.2.3 Bytes, Byte Order and Rotation

A byte is an 8-bit field, but bytes add one question: when an integer is
stored in memory, which byte comes first?

#### Bytes by Shifting versus Bytes in Memory

`(x >> 8*k) & 0xFF` extracts byte `k` of the *value* `x`, counting from
the least significant end; it is arithmetic on values, the same on every
machine. Memory is different. Any object may be read as an array of
`unsigned char` (C11 §6.5p7, §6.2.6.1p4; see
[§6.4.2](06-structs-enums-unions.md#642-effective-type-and-strict-aliasing)),
and which byte sits at the lowest
address is the machine's *endianness*. x86-64 and most ARM systems are
*little-endian* (least significant byte first); network protocols are
often *big-endian*, the order we write on paper. The names come from
*Gulliver's Travels*, where nations warred over which end of an egg to
crack, and the choice is as arbitrary. The cure is never to copy an integer's bytes to a file but to encode them
with shifts, so the byte order belongs to the format, not the machine. The
encoder of [§10.4.2](10-file-io.md#1042-an-explicit-wire-format) does
exactly that:

```c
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
```

The cast `(uint32_t)in[k]` is essential: without it `in[3] << 24`
overflows `int` when the byte is `0x80` or more, the trap of Example 11.5.

**Example 11.15** (bytes by shifting versus bytes in memory). The bytes
of `x = 0x12345678`, by value and in memory. Through an `unsigned char *`
they come out least significant first because x86-64 is little-endian; a
big-endian machine would change the second line but not the first.

```text
--- Example 11.15: bytes by shifting versus bytes in memory
by shifting:   78 56 34 12   (byte k = (x >> 8k) & 0xFF, k = 0..3)
in memory:     78 56 34 12   (p[0] .. p[3], p = (unsigned char *)&x)
put_u32_le:    78 56 34 12; get_u32_le -> 0x12345678
```

#### Rotations and Byte Swaps

A *rotation* is a shift in which the bits that fall off one end re-enter
at the other, like the digits of a combination lock. C has no rotation
operator, but two shifts and an OR express one:

```c
static uint32_t rotl32(uint32_t x, unsigned r)
{
    return (x << (r & 31)) | (x >> ((32 - r) & 31));
}
```

The `& 31` keeps it defined: the textbook form `(x << r) | (x >> (32 − r))`
shifts by 32 when `r = 0` (Exercise 11.18). GCC compiles the safe pattern
to a single `rol`, so it costs nothing. Hash functions and ciphers use
rotations to mix high bits into low ones without losing any.

A *byte swap* reverses the order of the bytes, converting between little-
and big-endian. With masks and shifts:

```c
static uint32_t bswap32(uint32_t x)
{
    return ((x & 0x000000FFu) << 24) | ((x & 0x0000FF00u) << 8) |
           ((x & 0x00FF0000u) >> 8)  | ((x & 0xFF000000u) >> 24);
}
```

GCC compiles this, and `__builtin_bswap32`, to one `bswap` instruction.
POSIX's `htonl` is a byte swap on little-endian hosts.

**Example 11.16** (rotations and byte swaps). The program also checks
that `rotr32` undoes `rotl32` for every count on 4096 words.

```text
--- Example 11.16: rotations and byte swaps
rotl32(0x80000001, 1) = 0x00000003
rotl32(0x12345678, 8) = 0x34567812
rotr32(0x12345678, 8) = 0x78123456
rotl32(0x12345678, 0) = 0x12345678
bswap32(0x12345678)   = 0x78563412
```

#### Exercises

**Exercise 11.16.** Write `bswap16` for a `uint16_t` and give
`bswap16(0xABCD)`.

<details><summary>Answer</summary>

`(uint16_t)((x << 8) | (x >> 8))`. The promotion to `int` makes `x << 8`
safe (it is at most `0xFFFF00`, which fits easily in `int`), and the cast
discards the high byte that moved above bit 15. The result is `0xCDAB`.

</details>

**Exercise 11.17.** Compute `rotl32(0x12345678, 4)`.

<details><summary>Answer</summary>

A rotation by 4 moves one hex digit: the leading `1` goes to the end,
giving `0x23456781`.

</details>

**Exercise 11.18.** Explain why `(x << r) | (x >> (32 − r))` is undefined
for one value of `r` in `0 … 31`, and what x86 would compute there if the
compiler emitted the instructions naively.

<details><summary>Answer</summary>

For `r = 0` the right shift is by 32, which equals the width of `uint32_t`
(C11 §6.5.7p3). The x86 shift masks its count to five bits, so `x >> 32` would
compute `x >> 0 = x`, and the OR would give `x | x = x`, the right answer
by accident. A compiler may rely on the shift never being 32, so the
accident is not guaranteed; UBSan reports it.

</details>

## 11.3 Two's-Complement Identities and Counting Bits

The identity `−x = ~x + 1` of [§11.1.1](#1111-binary-hexadecimal-and-twos-complement)
is the source of a family of one-line tricks, collected in Warren's
*Hacker's Delight* (Warren 2012) and Knuth's volume on bitwise techniques
(Knuth 2011). This sub chapter derives the most useful: clearing and
isolating the lowest set bit, counting bits three ways, and the Gray code,
each checked on at least 65,536 words.

### 11.3.1 The Lowest Set Bit

Two expressions, `x & (x − 1)` and `x & −x`, act on the lowest set bit and
cover a surprising range of uses.

#### Clearing It: x & (x − 1)

Write `x` as a prefix, then its lowest 1, then some zeros:
`x = P 1 0…0`. Subtracting 1 borrows from that lowest 1, exactly as
`1000 − 1 = 0999` borrows in decimal: `x − 1 = P 0 1…1`. The prefix `P` is
untouched, the lowest 1 becomes 0, and the zeros below it become ones. Now
AND the two words. The prefix survives (`P & P = P`), the lowest-1 position
gives `1 & 0 = 0`, and the tail gives `0 & 1 = 0`:

    x         = P 1 0 … 0
    x − 1     = P 0 1 … 1
    x & (x−1) = P 0 0 … 0

So `x & (x − 1)` *clears the lowest set bit*. Repeated, it reaches 0 after
as many steps as `x` has set bits, the idea behind Kernighan's popcount
([§11.3.2](#1132-population-count-three-ways)), which K&R's Exercise 2-9 asks the reader to explain (Kernighan
and Ritchie 1988). And a power of two has exactly one set bit, so clearing
it leaves 0:

```c
static bool is_power_of_two(unsigned value)
{
    return value != 0 && (value & (value - 1)) == 0;
}
```

The `value != 0` matters: `0 & (0 − 1) = 0 & UINT_MAX = 0`, so the bit
test alone would accept 0. A ring buffer runs this test before replacing
`i % n` by `i & (n − 1)`
([§8.2.3](08-data-structures.md#823-production-rings-masks-and-free-running-counters)).

**Example 11.17** (x & (x − 1) clears the lowest set bit). Starting from
`0x58`, each line shows `x`, `x − 1` and their AND. Then the program counts
the values in `[0, 65536]` that pass `is_power_of_two`: 17, namely
`2⁰ … 2¹⁶`.

```text
--- Example 11.17: x & (x - 1) clears the lowest set bit
x = 0101 1000 (0x58)   x - 1 = 0101 0111   x & (x - 1) = 0101 0000
x = 0101 0000 (0x50)   x - 1 = 0100 1111   x & (x - 1) = 0100 0000
x = 0100 0000 (0x40)   x - 1 = 0011 1111   x & (x - 1) = 0000 0000
steps to reach 0: 3
is_power_of_two: 64 true, 72 false, 0 false; powers of two in [0, 65536]: 17
```

#### Isolating It: x & −x

Now combine `x` with `−x = ~x + 1`. The complement `~x` inverts every bit:
`~x = ~P 0 1…1`. Adding 1 carries through the trailing ones and stops at the
0, giving `−x = ~P 1 0…0`. AND with `x`:

    x       =  P 1 0 … 0
    −x      = ~P 1 0 … 0
    x & −x  =  0 1 0 … 0

The prefix meets its complement and vanishes: `x & −x` *isolates the
lowest set bit*. With `x` unsigned it is defined for every value (0 gives
0).

Its best-known application is the *Fenwick tree* (Fenwick 1994), which
keeps prefix sums of a changing array. Plain storage makes a query `O(n)`;
running totals make an update `O(n)`. The Fenwick tree does both in
`O(log n)` with one array, where `t[i]` holds the sum of the
`lowbit(i) = i & −i` elements ending at `i`:

    t[i] = a[i − lowbit(i) + 1] + … + a[i].

So `t[8]` covers `a[1..8]`, `t[6]` covers `a[5..6]` and `t[7]` covers just
`a[7]`. A prefix sum walks *down*, stripping the lowest set bit at each
step; an update walks *up*, adding it:

```c
for (; i > 0; i -= i & (0u - i)) s += t[i];        /* prefix(i)     */
for (; i <= n; i += i & (0u - i)) t[i] += delta;    /* a[i] += delta */
```

Think of nested bank accounts, each recording the deposits of a block of
days whose length is a power of two. The balance up to day 7 adds the
accounts for day 7, days 5–6 and days 1–4, one per set bit of 7; a deposit
on day 3 must be entered in every account whose block contains it.

**Example 11.18** (x & −x and a Fenwick tree). A tree over
`a = 5 2 9 1 7 3 8 6`, checked against naive sums; then `a[3]` grows by 10.

```text
--- Example 11.18: x & -x and a Fenwick tree
x = 0x58, -x = 0xFFFFFFA8, x & -x = 0x08
a[1..8]     = 5 2 9 1 7 3 8 6
prefix sums = 5 7 16 17 24 27 35 41
prefix(7) = 35 reads t[] at 7 6 4
add 10 to a[3]: updates t[] at 3 4 8; now prefix(8) = 51, prefix(2) = 7
```

`prefix(7) = t[7] + t[6] + t[4] = 8 + 10 + 17 = 35`. The update touches
`t[3]`, `t[4]`, `t[8]`, so `prefix(8)` becomes 51 and `prefix(2)` stays 7.

#### Counting Trailing and Leading Zeros

The position of the lowest set bit is the number of *trailing zeros*,
`ctz(x)`; the number of zeros above the highest set bit is the number of
*leading zeros*, `clz(x)`. For a 32-bit `x ≠ 0`, `31 − clz(x)` is
`⌊log₂ x⌋`. GCC's `__builtin_ctz` and `__builtin_clz` compile to single
instructions, and both are *undefined for 0*, inheriting the rule of x86's
old `bsf` and `bsr`. C23's `stdc_trailing_zeros` and `stdc_leading_zeros`
define the result for 0 as the width. A portable ctz follows from
isolation: `ctz(x) = popcount((x & −x) − 1)`. And clz rounds up to a power
of two, as when sizing hash tables or the growable arrays of
[Chapter 7](07-dynamic-memory.md#742-amortized-cost-and-growth-policy):
for `1 < x ≤ 2³¹`,

    next_pow2(x) = 1 << (32 − clz(x − 1)).

For `x > 2³¹` the shift count would be 32. A second method subtracts 1,
*smears* the highest set bit downward with `x |= x >> 1; x |= x >> 2; …
x |= x >> 16;`, and adds 1 back.

**Example 11.19** (counting trailing and leading zeros). `0x58` has three
trailing and 25 leading zeros, so `⌊log₂ 88⌋ = 6`.

```text
--- Example 11.19: counting trailing and leading zeros
ctz(0x58) = 3, clz(0x58) = 25, floor(log2(0x58)) = 6
popcount((x & -x) - 1) = 3
next power of two: 1 -> 1, 64 -> 64, 65 -> 128, 100 -> 128, 1000 -> 1024
```

The two `next_pow2` methods are checked against each other and the
definition for every `x` from 1 to 65,536.

#### Exercises

**Exercise 11.19.** What do `x & (x + 1)` and `x | (x + 1)` do? Try them on
`0x57 = 0101 0111` and `0x58 = 0101 1000`.

<details><summary>Answer</summary>

Adding 1 turns the trailing ones into zeros and the lowest 0 into a 1.
`x & (x + 1)` therefore clears the trailing ones: `0x57 & 0x58 = 0x50`.
`x | (x + 1)` sets the lowest 0 bit: `0x58 | 0x59 = 0x59`.

</details>

**Exercise 11.20.** Implement a 64-bit bitset with `set`, `test`, `count`
and `next_set(from)`, which returns the smallest member `≥ from` or `−1`.
Use count-trailing-zeros.

<details><summary>Answer</summary>

Mask off the bits below `from`, then take ctz of what is left:

```c
static int bs_next_set(uint64_t s, unsigned from)
{
    if (from >= 64) return -1;                     /* avoid a 64-bit shift by 64 */
    uint64_t rest = s & (~UINT64_C(0) << from);
    return rest ? __builtin_ctzll(rest) : -1;      /* ctz is undefined for 0     */
}
```

`set` is `s | (UINT64_C(1) << i)`, `test` is `(s >> i) & 1`, and `count`
is a popcount ([§11.3.2](#1132-population-count-three-ways)). With members `{3, 17, 40, 63}`, `next_set(18)`
is 40 and `next_set(64)` is `−1`.

</details>

**Exercise 11.21.** In a Fenwick tree with `n = 16`, which entries does
`prefix(13)` read, and which does an update at index 5 write?

<details><summary>Answer</summary>

`13 = 1101₂`: strip the lowest set bit repeatedly, `13 → 12 → 8 → 0`, so
it reads `t[13]`, `t[12]`, `t[8]`. The update adds the lowest set bit:
`5 → 6 → 8 → 16`.

</details>

### 11.3.2 Population Count Three Ways

The *popcount* of a word is its number of set bits. It sizes bitsets,
measures Hamming distance (`popcount(a ^ b)`) and appears in chess engines
and error-correcting codes. Three standard methods have very different
costs.

#### Kernighan's Loop

The course's `count_set_bits` applies the trick of [§11.3.1](#1131-the-lowest-set-bit) until nothing is
left:

```c
static unsigned count_set_bits(unsigned value)
{
    unsigned count = 0;
    while (value != 0) {
        value &= value - 1;   /* clear the lowest set bit */
        count++;
    }
    return count;
}
```

The trick is credited to Kernighan, but Wegner (1960) published it. The
obvious alternative shifts right until the value is 0, so it runs once per
position up to the highest set bit: walking every floor of a building
rather than having each occupant ring a bell. Over all 16-bit values the
mean popcount is 8, while the mean shift-loop count is

    (1/2¹⁶) Σ (k+1)·2ᵏ,  k = 0 … 15   =   ((16 − 1)·2¹⁶ + 1) / 2¹⁶   ≈ 15.000015,

using `Σ_{k=0}^{n−1} (k+1)2ᵏ = (n − 1)2ⁿ + 1` (each value whose highest bit
is `k` takes `k + 1` steps, and there are `2ᵏ` such values).

**Example 11.20** (Kernighan's loop runs once per set bit).

```text
--- Example 11.20: Kernighan's loop runs once per set bit
     value    popcount  Kernighan steps  shift-loop steps
0x00000000         0                0                 0
0x000000FF         8                8                 8
0x00000058         3                3                 7
0x80000000         1                1                32
0xFFFFFFFF        32               32                32
mean over all 16-bit values: Kernighan 8.000000, shift loop 15.000015
```

Sparse words gain most (`0x80000000`: 1 step against 32); for
`0xFFFFFFFF` both loops take 32.

#### SWAR: Counting in Parallel Inside a Register

The second method treats the word as a row of small counters and adds
neighbours in parallel: *SWAR* (SIMD within a register), one instruction on
many fields at once, as long as no field overflows into the next.

```c
static unsigned popcount_swar(uint32_t x)
{
    x = x - ((x >> 1) & 0x55555555u);                  /* 16 two-bit counts  */
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);  /* 8 four-bit counts  */
    x = (x + (x >> 4)) & 0x0F0F0F0Fu;                  /* 4 byte counts      */
    return (x * 0x01010101u) >> 24;                    /* sum of the bytes   */
}
```

Step by step:

1. View `x` as sixteen 2-bit fields. A field with bits `b₁b₀` has value
   `2b₁ + b₀`; subtracting `b₁` leaves `b₁ + b₀`, its popcount. The mask
   `0x55555555 = 0101…01` picks out each `b₁` after the shift, so one
   subtraction computes all sixteen counts at once. No borrow crosses a
   field boundary, because `2b₁ + b₀ ≥ b₁`.
2. View the result as eight 4-bit fields, each holding two 2-bit counts.
   The mask `0x33333333 = 0011…0011` separates the lower and upper count,
   and the addition sums them. Each sum is at most 4, which fits in 4 bits.
3. Add each 4-bit count to its neighbour (`x + (x >> 4)`) and keep the
   lower nibble of each byte (`0x0F0F0F0F`). Each byte now holds its own
   popcount, at most 8. Here the mask can come *after* the addition,
   because a sum of at most 8 cannot carry out of its 4-bit field.
4. Multiplying by `0x01010101` adds `x`, `x << 8`, `x << 16` and `x << 24`.
   The top byte of the product is the sum of all four byte counts. The sum
   is at most 32, which fits in a byte, so no carry corrupts it.

About a dozen branch-free operations, `O(log w)` for a `w`-bit word: a
tournament of pairs, quartets, bytes and a final.

**Example 11.21** (SWAR popcount, one step at a time). The bytes of
`0xDEADBEEF` have popcounts 6, 5, 6 and 7.

```text
--- Example 11.21: SWAR popcount, one step at a time
x                        = 0xDEADBEEF
2-bit counts             = 0x9959699A
4-bit counts             = 0x33233334
byte counts              = 0x06050607
x * 0x01010101           = 0x18120D07
top byte = popcount      = 24
```

The byte counts read `06 05 06 07`. The product's top byte is
`0x18 = 24`; the lower bytes hold partial sums that the shift discards.

#### Hardware POPCNT and the Builtins

The third method is one instruction: `POPCNT` on x86 since about 2008,
exposed as `__builtin_popcount`. Whether the builtin becomes that
instruction depends on the target: with `-mpopcnt` it does; without, GCC
must assume the oldest x86-64 and calls libgcc's `__popcountdi2`. C23
standardizes the operation as `stdc_count_ones` in `<stdbit.h>`, which
glibc 2.39 provides.

| Method | Operations | Depends on input? | Portable C? |
|---|---|---|---|
| Kernighan's loop | about 3 per set bit | yes, `O(popcount)` | yes |
| SWAR | about 12 | no, `O(log w)` | yes |
| `POPCNT` | 1 instruction | no | builtin or C23 |

**Example 11.22** (three popcounts agree on 65,536 words). The words are
`v · 0x9E3779B1`, `v < 65536`, as in `theory_examples.c` (the multiplier is
a prime near `2³²/φ`, Knuth's multiplicative-hashing constant). Each is
counted by `count_set_bits`, `popcount_swar`, the builtin, a naive loop and
`stdc_count_ones`.

```text
--- Example 11.22: three popcounts agree on 65,536 words
words agreeing: 65536 of 65536; set bits 1048561, mean 15.9998 per word
```

A mean of almost exactly 16 is what random words give.

#### Exercises

**Exercise 11.22.** How many iterations does Kernighan's loop make for
`0xAAAAAAAA`, and how many does the shift loop make?

<details><summary>Answer</summary>

`0xA = 1010`, so each hex digit has two set bits: 16 iterations. The
shift loop runs to the highest set bit, bit 31: 32 iterations.

</details>

**Exercise 11.23.** Extend `popcount_swar` to `uint64_t`.

<details><summary>Answer</summary>

Widen each mask to 64 bits (`0x5555555555555555`, `0x3333333333333333`,
`0x0F0F0F0F0F0F0F0F`), multiply by `0x0101010101010101` and shift right by
56. The byte sum is at most 64, which still fits in a byte. The program
checks it against `__builtin_popcountll` on 65,536 words.

</details>

**Exercise 11.24.** The *parity* of a word is its popcount modulo 2. Compute
it with five XOR-and-shift steps, and give the parity of `0xDEADBEEF`.

<details><summary>Answer</summary>

`x ^= x >> 16; x ^= x >> 8; x ^= x >> 4; x ^= x >> 2; x ^= x >> 1;
return x & 1;`. Each step folds the upper half onto the lower half with
XOR, which adds bits modulo 2. `popcount(0xDEADBEEF) = 24` is even, so the
parity is 0.

</details>

### 11.3.3 Gray Codes

The last identity of THEORY.md is `x ^ (x >> 1)`, the *reflected binary
Gray code*. It orders the `2ᴺ` patterns of `N` bits so that successive
patterns differ in exactly one bit. Frank Gray of Bell Labs patented its
use in 1953, and it is still in every rotary encoder.

#### The Reflected Gray Code

Binary counting can change many bits at once: 3 to 4 is `011` to `100`.
The *reflected* construction avoids that: list the 1-bit code `0, 1`
forwards with a 0 in front, then backwards with a 1 in front, giving
`00, 01, 11, 10`, and repeat. At the seam only the new leading bit changes.

The closed form `g(i) = i ^ (i >> 1)` gives the same sequence. Bit `k` of
`g(i)` records whether bits `k` and `k + 1` of `i` *differ*. Going to
`i + 1` flips a run of low bits together, so only the neighbour pair at the
top edge of the run changes its status: one bit of `g` changes.

**Example 11.23** (the 3-bit reflected Gray code). The last column is the
ctz of `g(i) ^ g(i − 1)`.

```text
--- Example 11.23: the 3-bit reflected Gray code
i  binary  gray   bit that changes from the previous code
0  000     000    -
1  001     001    0
2  010     011    1
3  011     010    0
4  100     110    2
5  101     111    0
6  110     101    1
7  111     100    0
wrap-around 7 -> 0 changes 1 bit
```

The changing bit follows the ruler sequence `0 1 0 2 0 1 0`, the trailing
zeros of `i`. The code is also *cyclic*.

#### Decoding, and Why Encoders Use It

To decode, bit `k` of `i` is the XOR of bits `k` and above of `g`, a
*prefix XOR* that five fold steps compute:

```c
static uint32_t gray_decode(uint32_t g)
{
    g ^= g >> 1;
    g ^= g >> 2;
    g ^= g >> 4;
    g ^= g >> 8;
    g ^= g >> 16;
    return g;
}
```

A *rotary encoder* reads a shaft's angle from a disc with one track per
bit. Its sensors are never perfectly aligned, so at a boundary some bits
switch before others. In binary, between 3 (`011`) and 4 (`100`) any
mixture from `000` to `111` can be read. With a Gray code only one bit is
in transit, so the reading is the old position or the new one.

**Example 11.24** (decoding, and why encoders use Gray code). The misread
model lets any subset of the changing bits flip first and reports the worst
distance from the nearer true position.

```text
--- Example 11.24: decoding, and why encoders use Gray code
decode(encode(i)) == i for all 65536 16-bit i: yes
all 65535 steps change exactly one bit: yes
3-bit wheel, worst misread mid-transition: binary 3 positions, Gray 0
8-bit wheel, worst misread mid-transition: binary 127 positions, Gray 0
```

An 8-bit binary disc can be off by 127 between 127 and 128, where every
bit changes; the Gray disc is never off.

#### Exercises

**Exercise 11.25.** Compute the Gray code of 10 and decode it back.

<details><summary>Answer</summary>

`10 = 1010`, `10 >> 1 = 0101`, XOR `1111 = 15`. Decoding `1111` by
prefix XOR from the top: `1, 1⊕1 = 0, 0⊕1 = 1, 1⊕1 = 0`, giving
`1010 = 10`.

</details>

**Exercise 11.26.** Prove that `g(i) ^ g(i + 1)` is a power of two for
every `i < 2ᴺ − 1`, and say which power.

<details><summary>Answer</summary>

`i ^ (i + 1)` is a run of `t + 1` ones, where `t` is the number of trailing
ones of `i`: `i ^ (i+1) = 2^{t+1} − 1`. Since XOR distributes over the
shift, `g(i) ^ g(i+1) = r ^ (r >> 1)` with `r = 2^{t+1} − 1`, and
`r ^ (r >> 1) = 2ᵗ`. The changing bit is bit `t`, the position of the
lowest 0 of `i`.

</details>

**Exercise 11.27.** Use the 3-bit Gray code to list all subsets of
`{a, b, c}` so that each subset differs from the previous one by adding or
removing a single element. Map bit 0 to `a`, bit 1 to `b`, bit 2 to `c`.

<details><summary>Answer</summary>

The codes `000, 001, 011, 010, 110, 111, 101, 100` give `{}`, `{a}`,
`{a,b}`, `{b}`, `{b,c}`, `{a,b,c}`, `{a,c}`, `{c}`. Algorithms that
enumerate subsets this way can update a running total with one addition or
subtraction per step instead of recomputing it.

</details>

## 11.4 Bit Reversal and the Fast Fourier Transform

The last application of the chapter is its most consequential. The
*discrete Fourier transform* (DFT) decomposes a sampled signal into
frequencies; it underlies audio and image compression, spectral analysis,
the solution of differential equations, and fast multiplication of large
numbers. Computed from its definition it costs `O(N²)` operations. The
*fast Fourier transform* (FFT) of Cooley and Tukey (1965) computes the same
numbers in `O(N log N)`, and its in-place form begins by permuting the input
by a purely bitwise rule: element `i` moves to the position whose index is
`i` written backwards in binary. This sub chapter explains the permutation,
derives the FFT from it, and checks the result against the slow definition
and against an energy identity.

### 11.4.1 Bit Reversal

For an index of `b` bits, `rev(i)` is the index whose binary digits are
those of `i` in reverse order. With `b = 4`, `1 = 0001` becomes `1000 = 8`.
This section computes `rev` two ways and looks at the permutation it
defines.

#### The Bit-Reversal Permutation

THEORY.md's example program reverses an index one bit at a time:

```c
static unsigned bit_reverse(unsigned x, unsigned bits)
{
    unsigned r = 0;
    for (unsigned i = 0; i < bits; i++) r |= ((x >> i) & 1u) << (bits - 1 - i);
    return r;
}
```

Bit `i` is read with the `test_bit` pattern and written to position
`bits − 1 − i` with the `set_bit` pattern: the odometer read in a mirror.

Reversal is an *involution*: reversing twice restores the original, so
`rev(rev(i)) = i`. The permutation therefore splits the indices into fixed
points (*palindromes* such as `0110`) and pairs `{i, rev(i)}`. To apply it
to an array in place, walk the indices and swap `x[i]` with `x[rev(i)]`
only when `rev(i) > i`, so that each pair is swapped once:

```c
for (unsigned i = 0; i < n; i++) {
    unsigned j = bit_reverse(i, bits);
    if (j > i) { double complex t = x[i]; x[i] = x[j]; x[j] = t; }
}
```

Swapping on `j != i` would swap every pair twice and undo itself.

**Example 11.25** (the bit-reversal permutation for N = 16).

```text
--- Example 11.25: the bit-reversal permutation for N = 16
i    :  0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15
rev i:  0  8  4 12  2 10  6 14  1  9  5 13  3 11  7 15
bit_reverse(1, 4 bits) = 8; fixed points 4; swaps needed 6
```

The fixed points are the palindromes 0, 6, 9, 15; the other 12 indices
form 6 pairs. In the second row, even indices land in the first half and
odd ones in the second: the key to the FFT.

#### Reversing a Whole Word in log₂ w Steps

The loop costs one step per bit. The SWAR idea of [§11.3.2](#1132-population-count-three-ways) reverses a
32-bit word in five steps: swap adjacent bits, then adjacent pairs, then
nibbles, then bytes, then the two halves.

```c
static uint32_t reverse32(uint32_t x)
{
    x = ((x >> 1) & 0x55555555u) | ((x & 0x55555555u) << 1);   /* bits    */
    x = ((x >> 2) & 0x33333333u) | ((x & 0x33333333u) << 2);   /* pairs   */
    x = ((x >> 4) & 0x0F0F0F0Fu) | ((x & 0x0F0F0F0Fu) << 4);   /* nibbles */
    x = ((x >> 8) & 0x00FF00FFu) | ((x & 0x00FF00FFu) << 8);   /* bytes   */
    return (x >> 16) | (x << 16);                              /* halves  */
}
```

Reversing a sequence of length `2ᵏ` means swapping its halves and
reversing each half. Unrolled, each level swaps blocks of one size
everywhere at once, using the masks of SWAR popcount to move fields instead
of adding them. For a `b`-bit index, `rev_b(i) = reverse32(i) >> (32 − b)`.
ARM has this as one instruction (`RBIT`); x86 does not.

**Example 11.26** (reversing a 32-bit word in five steps). In
`0x12345678` each hex digit is reversed and the digits come out in reverse
order: `8 = 1000` becomes `1`, `7 = 0111` becomes `E`.

```text
--- Example 11.26: reversing a 32-bit word in five steps
reverse32(0x00000001) = 0x80000000
reverse32(0x12345678) = 0x1E6A2C48
agrees with the 32-step loop on 65536 words: yes
bit_reverse(5, 4) = reverse32(5) >> 28 = 10
```

#### Exercises

**Exercise 11.28.** Compute `rev(5)` with 3 bits, `rev(6)` with 4 bits and
`rev(3)` with 5 bits.

<details><summary>Answer</summary>

`101 → 101 = 5` (a palindrome). `0110 → 0110 = 6`. `00011 → 11000 = 24`.
The number of bits matters: the same `x` has different reversals at
different widths.

</details>

**Exercise 11.29.** Production FFTs avoid calling `bit_reverse` for every
index. Write `rev_increment(r, n)` that, given `r = rev(i)` for `n = 2ᵇ`,
returns `rev(i + 1)` in amortized `O(1)` time.

<details><summary>Answer</summary>

Adding 1 to `i` flips its trailing ones and its lowest 0. In the reversed
word those are the *leading* ones and the highest 0, so increment from the
top down:

```c
static unsigned rev_increment(unsigned r, unsigned n)
{
    unsigned bit = n >> 1;
    while (r & bit) {      /* clear leading ones, from the top */
        r ^= bit;
        bit >>= 1;
    }
    return r | bit;        /* set the first 0 found */
}
```

Half the calls stop after one test, a quarter after two, and so on, so the
average cost is below 2 iterations. The program checks it against
`bit_reverse` for every `n` from 2 to 1024.

</details>

**Exercise 11.30.** How many swaps does the in-place permutation need for
`N = 8`? Show that a `b`-bit reversal has `2^{⌈b/2⌉}` fixed points.

<details><summary>Answer</summary>

For `N = 8`: `rev = 0 4 2 6 1 5 3 7`, fixed points 0, 2, 5, 7, so
`(8 − 4)/2 = 2` swaps (1↔4 and 3↔6). A palindrome of `b` bits is fixed by
its first `⌈b/2⌉` bits, which are free, so there are `2^{⌈b/2⌉}` of them.
The program checks the count for `b = 1 … 12`.

</details>

### 11.4.2 The Radix-2 FFT

This section defines the DFT, splits it into even and odd halves, shows
that repeated splitting produces the bit-reversal order, and checks the
in-place algorithm two independent ways.

#### The DFT and Its Cost

Given `N` complex samples `x₀ … x_{N−1}`, the DFT produces `N` complex
coefficients

    X_k = Σ x_n · e^{−2πi kn/N},   n = 0 … N−1,   k = 0 … N−1.

`X_k` measures how much of the frequency "`k` cycles per `N` samples" the
signal contains. C11's `<complex.h>` (§7.3) provides `double complex`, `I`,
`cexp`, `cabs`, `creal`, `cimag` and `conj`.

Computed straight from the definition, each of the `N` outputs needs `N`
complex multiplications, `N²` in total. For `N = 2²⁰`, about a million
samples (24 seconds of mono CD audio), that is `10¹²` multiplications.

Two signals make good tests. An *impulse* (`x₀ = 1`, others 0) contains
every frequency equally, `X_k = 1`. A *constant* contains only frequency 0:
`X₀ = N`, because the other sinusoids sum to zero over whole cycles.

**Example 11.27** (the DFT of an impulse and of a constant). The
program's `dft` evaluates the definition directly for `N = 8`, on the
impulse `1 0 0 0 0 0 0 0` and the constant `1 1 1 1 1 1 1 1`.

```text
--- Example 11.27: the DFT of an impulse and of a constant
impulse:  |X| = 1.000 1.000 1.000 1.000 1.000 1.000 1.000 1.000
constant: |X| = 8.000 0.000 0.000 0.000 0.000 0.000 0.000 0.000
complex multiplications: N^2 = 64 for N = 8
```

#### Splitting Even and Odd Indices

The FFT rests on one observation. Split the sum into even-indexed samples
`n = 2m` and odd-indexed ones `n = 2m + 1`, and write `w_N = e^{−2πi/N}`:

    X_k = Σ_m x_{2m} w_N^{2mk} + w_N^k Σ_m x_{2m+1} w_N^{2mk}.

Since `w_N² = w_{N/2}`, both sums are DFTs of length `N/2`: the transform
`E_k` of the even samples and `O_k` of the odd ones. They are periodic in
`k` with period `N/2`, and `w_N^{k+N/2} = −w_N^k`, so

    X_k       = E_k + w_N^k · O_k,
    X_{k+N/2} = E_k − w_N^k · O_k,      k = 0 … N/2 − 1.

One DFT of size `N` has become two of size `N/2`, plus `N/2`
multiplications by the *twiddle factors* `w_N^k`. Repeating the split
until the pieces have size 1 (whose DFT is the sample itself) gives the
recurrence `M(N) = 2M(N/2) + N/2` for the number of multiplications, so
`M(N) = (N/2) log₂ N`. That is the whole speed-up: `log₂ N` levels, each
costing `N/2` multiplications.

Where does bit reversal come in? The first split sorts indices by their
*lowest* bit, evens first; the second split by bit 1; and so on. So the
lowest bit decides the most significant part of the final position, and
element `i` ends at position `rev(i)`. Picture a deck dealt alternately
into two piles, each pile dealt again, `log₂ N` times. A recursive FFT
reorders implicitly; an in-place FFT permutes once, at the start.

**Example 11.28** (recursive even/odd splitting produces bit-reversed
order). The program splits a list of indices recursively and prints the
order of the size-1 pieces.

```text
--- Example 11.28: recursive even/odd splitting produces bit-reversed order
N = 8:  leaves in order: 0 4 2 6 1 5 3 7
        bit_reverse(i,3): 0 4 2 6 1 5 3 7
N = 16: leaves match bit_reverse(i, 4): yes
```

#### Butterflies in Place

After the permutation, the transform is built bottom-up in place: pass 1
makes transforms of length 2, pass 2 of length 4, for `log₂ N` passes. Each
step is a *butterfly*, named for the shape of its data-flow diagram:

    (u, v) → (u + w·v,  u − w·v).

From the example program:

```c
for (unsigned len = 2; len <= n; len <<= 1) {
    for (unsigned s = 0; s < n; s += len) {
        for (unsigned k = 0; k < len / 2; k++) {
            double complex w = cexp(-2.0 * BOOK_PI * I * k / len);
            double complex u = x[s + k], t = w * x[s + k + len / 2];
            x[s + k] = u + t;
            x[s + k + len / 2] = u - t;
        }
    }
}
```

THEORY.md's version updates the twiddle factor by repeated multiplication
(`wk *= w`), which lets rounding errors accumulate; this one computes each
factor directly, and libraries such as FFTW precompute a table.

The test signal is THEORY.md's: a sine of amplitude 1 at frequency bin 3
plus a cosine of amplitude 0.5 at bin 5, with `N = 16`:

    x_n = sin(2π·3n/16) + 0.5·cos(2π·5n/16).

Writing `sin θ = (e^{iθ} − e^{−iθ})/2i` and `cos θ = (e^{iθ} + e^{−iθ})/2`,
each real sinusoid is two complex ones, at bins `k` and `N − k`. The DFT
picks up `N` times each coefficient: `X₃ = N/(2i) = −8i`, `X₁₃ = +8i`,
`X₅ = 0.5·N/2 = 4`, `X₁₁ = 4`, and zero everywhere else. So
`|X₃| = N/2 = 8` and `|X₅| = 0.5·N/2 = 4`.

**Example 11.29** (a two-tone signal through the FFT).

```text
--- Example 11.29: a two-tone signal through the FFT
|X[k]|, k = 0..7 : 0.000 0.000 0.000 8.000 0.000 4.000 0.000 0.000
|X[k]|, k = 8..15: 0.000 0.000 0.000 4.000 0.000 8.000 0.000 0.000
|X[3]| = 8.000000, |X[5]| = 4.000000, |X[11]| = 4.000000, |X[13]| = 8.000000
X[3] = 0.000000 -8.000000i, X[5] = 4.000000 +0.000000i
FFT vs naive DFT max error below 1e-13: yes; butterflies: 32
```

Four nonzero bins: the sine imaginary, the cosine real, mirrored at
`N − k`. The difference from the naive DFT is a few times `10⁻¹⁴`
(THEORY.md printed `2.66e-14`; the digits depend on rounding), so only the
bound is printed. 32 butterflies is `(N/2) log₂ N = 8 · 4`.

#### Parseval's Theorem and the Operation Count

A second, independent check needs no reference transform at all.
*Parseval's theorem* for the DFT says

    Σ |x_n|²  =  (1/N) Σ |X_k|².

Signal energy equals spectrum energy, because the sinusoids
`e^{2πikn/N}` are orthogonal with squared length `N`: the DFT is `√N` times
a unitary change of basis, Pythagoras in rotated coordinates. Here the sine
contributes `N/2 = 8` and the cosine `0.25 · N/2 = 2`, a total of 10. An FFT with a wrong
twiddle factor can still show plausible peaks, but it will almost never
conserve energy.

**Example 11.30** (Parseval's theorem and the operation count). The first
line checks Parseval; on the spectrum side the four bins give
`(8² + 8² + 4² + 4²)/16 = 160/16 = 10`. The table compares the FFT's
`(N/2) log₂ N` butterflies with the DFT's `N²` products; their ratio is
`2N / log₂ N`.

```text
--- Example 11.30: Parseval's theorem and the operation count
sum|x|^2 = 10.000000, sum|X|^2/N = 10.000000
      N   butterflies (N/2)log2N   DFT products N^2      ratio
     16                       32                256        8.0
    256                     1024              65536       64.0
   4096                    24576           16777216      682.7
  65536                   524288         4294967296     8192.0
1048576                 10485760      1099511627776   104857.6
```

At a million points the FFT does a hundred thousand times less work. A
1024-point run counts exactly `512 · 10 = 5120` butterflies. Gauss had used
the same splitting around 1805 for asteroid orbits, but his notes appeared
only after his death; Cooley and Tukey made the method widely known.

#### Exercises

**Exercise 11.31.** Compute the DFT of the shifted impulse `x₁ = 1`, all
other samples 0, for `N = 8`. What are `|X_k|` and `X₂`?

<details><summary>Answer</summary>

`X_k = e^{−2πik/8}`, so `|X_k| = 1` for every `k`: shifting a signal in
time only changes the phases of its spectrum. `X₂ = e^{−iπ/2} = −i`.

</details>

**Exercise 11.32.** For `N = 1024`, how many butterflies does the radix-2
FFT perform, how many products does the naive DFT compute, and what is
their ratio?

<details><summary>Answer</summary>

`(1024/2) · 10 = 5120` butterflies, `1024² = 1,048,576` products, ratio
`1048576 / 5120 = 204.8`, which is `2N / log₂ N`.

</details>

**Exercise 11.33.** The radix-2 FFT needs `N` to be a power of two. Give
two ways to transform 1000 samples.

<details><summary>Answer</summary>

Pad with zeros to `N = 1024` (the next power of two, found with
`next_pow2` from Example 11.19); this computes the spectrum on a finer
frequency grid, not the same 1000 coefficients. Or use a mixed-radix FFT,
which splits by the factors of `1000 = 2³ · 5³`; libraries such as FFTW
handle any `N` in `O(N log N)`.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd ed.,
  Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- H. S. Warren, *Hacker's Delight*, 2nd ed., Addison-Wesley, 2012.
- D. E. Knuth, *The Art of Computer Programming, Volume 4A: Combinatorial
  Algorithms, Part 1*, Addison-Wesley, 2011.
- P. Wegner, *A technique for counting ones in a binary computer*,
  Communications of the ACM, 1960.
- P. M. Fenwick, *A new data structure for cumulative frequency tables*,
  Software: Practice and Experience, 1994.
- J. W. Cooley and J. W. Tukey, *An algorithm for the machine calculation
  of complex Fourier series*, Mathematics of Computation, 1965.
- D. M. Ritchie, *The development of the C language*, ACM SIGPLAN Notices
  (HOPL-II), 1993.
