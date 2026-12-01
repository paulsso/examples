/*
 * ============================================================================
 *  theory_ub.cpp — optimizer transformations licensed by UB (THEORY.md Ch. 6)
 * ============================================================================
 *
 *  This file is never executed. `make theory` compiles it to assembly twice:
 *
 *    theory_ub.s          -O2                      (the standard dialect)
 *    theory_ub_dialect.s  -O2 -fwrapv -fno-strict-aliasing
 *                             -fno-delete-null-pointer-checks
 *
 *  and theory_examples reads both files and asserts which instructions the
 *  optimizer kept or deleted. Each function pairs a UB-licensed rewrite
 *  with a twin that has no UB, so the difference is attributable to the
 *  rule, not to the optimizer being clever in general.
 *
 *  extern "C" keeps the symbol names unmangled, so the asm labels are the
 *  function names verbatim.
 * ============================================================================
 */

extern "C" {

/* Signed overflow is UB, so x + 1 > x for every x the program may hold:
 * the comparison folds to `false`. */
bool ub_signed_wrap_check(int x) { return x + 1 < x; }

/* Unsigned arithmetic is modular, so the test is real: true iff x == UINT_MAX. */
bool ub_unsigned_wrap_check(unsigned x) { return x + 1 < x; }

/* (2x)/2 == x over the integers; with no signed overflow the compiler
 * may use the integer identity. */
int ub_mul_div_signed(int x) { return (x * 2) / 2; }

/* Modulo 2^32, (2x)/2 clears the top bit: the identity does not hold. */
unsigned ub_mul_div_unsigned(unsigned x) { return (x * 2) / 2; }

/* *p already executed, so p != nullptr on every defined path: the later
 * null test is dead code. */
int ub_null_after_deref(int* p)
{
    int v = *p;
    if (!p) return -1;
    return v;
}

/* Strict aliasing: an int and a float object cannot overlap, so the store
 * through b cannot change *a, and `return *a` becomes `return 1`. */
int ub_alias(int* a, float* b)
{
    *a = 1;
    *b = 2.0f;
    return *a;
}

/* Same types may alias: the reload must stay. */
int ub_alias_same_type(int* a, int* b)
{
    *a = 1;
    *b = 2;
    return *a;
}

/* No UB at all: the as-if rule alone (plus [expr.new] allocation elision)
 * lets the compiler drop the new/delete pair and return the constant. */
int asif_heap()
{
    int* p = new int(42);
    int v = *p;
    delete p;
    return v;
}

} // extern "C"
