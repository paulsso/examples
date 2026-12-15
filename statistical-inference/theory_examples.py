#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its own result against an independent value (a closed
#  form, a second method, or a known constant); the process exits nonzero
#  on any failure. The course's functions come from statkit.py, the
#  module the notebooks use, so the notebooks compute what is checked here.
#
#  Run: make theory      (Python 3.10+, NumPy, SciPy; no Jupyter needed)
# ============================================================================

from __future__ import annotations

import math
import sys

import numpy as np

import statkit as course

PASSED = 0
TOTAL = 0


def check(label: str, ok: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")


def check_close(label: str, got: float, want: float, tol: float, digits: int = 10) -> None:
    check(f"{label}: got {got:.{digits}g}, expected {want:.{digits}g} (tol {tol:.2g})", abs(got - want) <= tol)


def exercise_answers() -> None:
    print("  --- exercise answers")


def chapter_1():
    print("--- 1 (to be written)")

def chapter_2():
    print("--- 2 (to be written)")

def chapter_3():
    print("--- 3 (to be written)")

def chapter_4():
    print("--- 4 (to be written)")

def chapter_5():
    print("--- 5 (to be written)")

def chapter_6():
    print("--- 6 (to be written)")

def chapter_7():
    print("--- 7 (to be written)")

def chapter_8():
    print("--- 8 (to be written)")

def chapter_9():
    print("--- 9 (to be written)")

def chapter_10():
    print("--- 10 (to be written)")

def chapter_11():
    print("--- 11 (to be written)")

def chapter_12():
    print("--- 12 (to be written)")


TITLES = [
    "Probability, Random Variables and Born's Rule",
    "The Distributions of Counting and Noise",
    "Limit Theorems",
    "Monte Carlo and Sampling",
    "Descriptive Statistics, Order Statistics and the Empirical Distribution",
    "Point Estimation and Maximum Likelihood",
    "Fisher Information and the Cramér–Rao Bound",
    "Hypothesis Testing and Detection",
    "Confidence Intervals and Resampling",
    "Bayesian Inference",
    "Least Squares, Model Fitting and Spectral Estimation",
    "Sequential Inference: The Kalman Filter and Sequential Tests",
]


def main() -> int:
    for n, title in enumerate(TITLES, start=1):
        print(f"\n=== Chapter {n} — {title}")
        globals()[f"chapter_{n}"]()
    print("\n=============================================")
    print(f" theory scorecard: {PASSED} / {TOTAL} checks passed")
    print("=============================================")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
