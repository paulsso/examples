"""book_check.py - self-checking helpers for the book's example programs (Python).

Every chapter of the book has one program, book/examples/chNN.py. It prints
the output quoted in the chapter (```text blocks, checked verbatim by
site/book_check.py) and asserts every number the chapter states:

    from book_check import example, CHECK, CHECK_CLOSE, book_finish
    import qm                                   # the course module

    example("3.4", "The box ground state")
    CHECK_CLOSE(e1, math.pi**2 / 2, 1e-6, "E_1 = pi^2/2")
    CHECK(n_nodes == 0, "ground state has %d nodes", n_nodes)
    sys.exit(book_finish(3))                    # exit status 1 if any check failed

The output format is the same as book_check.h's (the C and C++ books).
Failures go to stderr, so they never disturb the quoted stdout. Importing
this module also puts the course directory (two levels up) on sys.path, so
the program can import the course module.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

_passed = 0
_failed = 0


def example(number: str, title: str) -> None:
    """Start the output of one worked example: '--- Example 3.4: title'."""
    print(f"\n--- Example {number}: {title}")


def _record(ok: bool, message: str) -> None:
    global _passed, _failed
    if ok:
        _passed += 1
        return
    _failed += 1
    frame = sys._getframe(2)
    print(f"FAIL {Path(frame.f_code.co_filename).name}:{frame.f_lineno}: {message}", file=sys.stderr)


def CHECK(cond, fmt: str = "", *args) -> None:  # noqa: N802 (named as in book_check.h)
    """CHECK(condition, "printf-style message", ...)."""
    _record(bool(cond), (fmt % args) if args else fmt)


def CHECK_CLOSE(got, want, tol, msg: str) -> None:  # noqa: N802
    """|got - want| <= tol, or a relative tolerance when |want| > 1 (as in book_check.h).
    NaN never passes."""
    g, w, t = float(got), float(want), float(tol)
    scale = abs(w) if abs(w) > 1.0 else 1.0
    ok = math.isfinite(g) and abs(g - w) <= t * scale
    _record(ok, f"{msg}: got {g:.17g}, want {w:.17g} (tol {t:.3g})")


def book_finish(chapter: int) -> int:
    """Print the summary line and return the process exit status."""
    print(f"\nChapter {chapter} examples: {_passed} checks passed, {_failed} failed")
    return 1 if _failed else 0
