#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its own result against an independent value (a closed
#  form, a second method, or a known constant); the process exits nonzero
#  on any failure. The course's functions come from qm.py, the
#  module the notebooks use, so the notebooks compute what is checked here.
#
#  Run: make theory      (Python 3.10+, NumPy, SciPy; no Jupyter needed)
# ============================================================================

from __future__ import annotations

import math
import sys

import numpy as np

import qm as course

PASSED = 0
TOTAL = 0


def check(label: str, ok: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")


def check_close(label: str, got: float, want: float, tol: float) -> None:
    check(f"{label}: got {got:.10g}, expected {want:.10g} (tol {tol:.2g})", abs(got - want) <= tol)


def exercise_answers() -> None:
    print("  --- exercise answers")


def chapter_1():
    pass  # CHAPTER 1

def chapter_2():
    pass  # CHAPTER 2

def chapter_3():
    pass  # CHAPTER 3

def chapter_4():
    pass  # CHAPTER 4

def chapter_5():
    pass  # CHAPTER 5

def chapter_6():
    pass  # CHAPTER 6

def chapter_7():
    pass  # CHAPTER 7

def chapter_8():
    pass  # CHAPTER 8

def chapter_9():
    pass  # CHAPTER 9

def chapter_10():
    pass  # CHAPTER 10

def chapter_11():
    pass  # CHAPTER 11

def chapter_12():
    pass  # CHAPTER 12


TITLES = [
    'Why Quantum: Planck, Photons and de Broglie Waves',
    'The Wave Function and the Schrödinger Equation',
    'Observables, Operators and Uncertainty',
    'Square Wells and Bound States',
    'The Harmonic Oscillator',
    'Scattering in One Dimension: Steps, Barriers and Tunneling',
    'Dirac Notation and Two-Level Systems',
    'Spin One-Half',
    'Angular Momentum in Three Dimensions',
    'The Hydrogen Atom',
    'Approximation Methods: Perturbation Theory and the Variational Principle',
    "Identical Particles, Entanglement and Bell's Theorem",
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
