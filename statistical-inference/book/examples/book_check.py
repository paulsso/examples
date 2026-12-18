"""book_check.py - self-checking helpers for the book's example programs (Python).

Every chapter of the book has one program, book/examples/chNN.py. It prints
the output quoted in the chapter (```text blocks, checked verbatim by
site/book_check.py) and asserts every number the chapter states:

    from book_check import example, CHECK, CHECK_CLOSE, book_finish
    import qm                                   # the course module

    example("3.4", "The box ground state")
    CHECK_CLOSE(e1, math.pi**2 / 2, 1e-6, "E_1 = pi^2/2")
    CHECK(n_nodes == 0, "ground state has %d nodes", n_nodes)
    print("max |H^2 - H| " + BELOW(err, 1e-12, "H idempotent"))  # prints '< 1e-12'
    sys.exit(book_finish(3))                    # exit status 1 if any check failed

The output format is the same as book_check.h's (the C and C++ books).
Failures go to stderr, so they never disturb the quoted stdout. Importing
this module also puts the course directory (two levels up) on sys.path, so
the program can import the course module.
"""

from __future__ import annotations

import math
import re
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


def _bound_text(b: float) -> str:
    """1e-05 -> '1e-5', 2.5e-12 -> '2.5e-12'."""
    return re.sub(r"e([+-])0(\d)", r"e\1\2", f"{b:g}")


def BELOW(value, bound, msg: str = "") -> str:  # noqa: N802
    """Check |value| < bound and return the text '< bound' (e.g. '< 1e-12').

    Use it for any printed value at rounding level: its digits depend on the
    platform's floating-point library, so the book prints only the bound."""
    v, b = float(value), float(bound)
    _record(math.isfinite(v) and abs(v) < b, f"{msg}: |{v:.3g}| not below {b:.0e}")
    return f"< {_bound_text(b)}"


def ABOVE(value, bound, msg: str = "") -> str:  # noqa: N802
    """Check |value| > bound and return the text '> bound'; the companion of BELOW
    for a loss of accuracy whose exact size depends on the platform."""
    v, b = float(value), float(bound)
    _record(math.isfinite(v) and abs(v) > b, f"{msg}: |{v:.3g}| not above {b:.0e}")
    return f"> {_bound_text(b)}"


def book_finish(chapter: int) -> int:
    """Print the summary line and return the process exit status."""
    print(f"\nChapter {chapter} examples: {_passed} checks passed, {_failed} failed")
    return 1 if _failed else 0
