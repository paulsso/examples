/* ============================================================================
 * book_check.h - self-checking helpers for the book's example programs.
 *
 * Every chapter of the book has one program, book/examples/chNN.c. It prints
 * the output quoted in the chapter (```text blocks, checked verbatim by
 * site/book_check.py) and asserts every number the chapter states:
 *
 *     example("3.4", "Verlet's shadow energy");
 *     CHECK_CLOSE(drift, h * h / 4.0, 1e-12, "drift equals h^2/4");
 *     CHECK(steps == 1000, "integrated %d steps", steps);
 *     return book_finish(3);   // exit status 1 if any check failed
 *
 * Failures go to stderr, so they never disturb the quoted stdout.
 * ========================================================================== */
#ifndef BOOK_CHECK_H
#define BOOK_CHECK_H

#include <math.h>
#include <stdarg.h>
#include <stdio.h>

static int book_checks_passed = 0;
static int book_checks_failed = 0;

/* Start the output of one worked example: "--- Example 3.4: title". */
static void example(const char *number, const char *title)
{
    printf("\n--- Example %s: %s\n", number, title);
}

static void book_check_(int ok, const char *file, int line, const char *fmt, ...)
{
    if (ok) {
        book_checks_passed++;
        return;
    }
    book_checks_failed++;
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "FAIL %s:%d: ", file, line);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    va_end(ap);
}

/* CHECK(condition, "printf-style message", ...) */
#define CHECK(cond, ...) book_check_((cond) ? 1 : 0, __FILE__, __LINE__, __VA_ARGS__)

/* |got - want| <= tol, or a relative tolerance when want is large. */
#define CHECK_CLOSE(got, want, tol, msg)                                              \
    do {                                                                              \
        double g_ = (got), w_ = (want), t_ = (tol);                                   \
        double s_ = fabs(w_) > 1.0 ? fabs(w_) : 1.0;                                  \
        book_check_(fabs(g_ - w_) <= t_ * s_, __FILE__, __LINE__,                     \
                    "%s: got %.17g, want %.17g (tol %.3g)", (msg), g_, w_, t_);       \
    } while (0)

/* Print the summary line and return the process exit status. */
static int book_finish(int chapter)
{
    printf("\nChapter %d examples: %d checks passed, %d failed\n",
           chapter, book_checks_passed, book_checks_failed);
    return book_checks_failed ? 1 : 0;
}

#endif /* BOOK_CHECK_H */
