#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its own result; the process exits nonzero on any failure.
#  Deterministic results are asserted; wall-clock timings are printed only
#  (they vary by machine — the ratios are the lesson, as in main.py).
#
#  Abstractions with several implementations behind one interface:
#    Scheme        — one step of a 1D periodic linear PDE + its von Neumann
#                    amplification factor: FTCS, upwind, Lax-Friedrichs,
#                    Lax-Wendroff (advection), FTCS (diffusion)
#    PoissonSolver — solve lap(u) = f with Dirichlet walls: Jacobi,
#                    red-black Gauss-Seidel, SOR, multigrid V-cycle, DST direct
#    Projector     — Helmholtz-Hodge projection on a periodic grid:
#                    spectral, central-difference
#
#  The course's own kernels are imported from main.py and reused.
#  Run: make theory      (Python 3.10+, NumPy only)
# ============================================================================

from __future__ import annotations

import abc
import cProfile
import io
import math
import pstats
import sys
import tracemalloc
from time import perf_counter

import numpy as np

import main as course

PASSED = 0
TOTAL = 0


def check(label: str, ok: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")


def check_close(label: str, got: float, want: float, tol: float) -> None:
    check(f"{label}: got {got:.8g}, expected {want:.8g} (tol {tol:.2g})",
          abs(got - want) <= tol)


def section(title: str) -> None:
    print("\n=============================================")
    print(" " + title)
    print("=============================================")


def best_ms(fn, repeat: int = 5) -> float:
    best = float("inf")
    for _ in range(repeat):
        t0 = perf_counter()
        fn()
        best = min(best, perf_counter() - t0)
    return best * 1e3


# ===========================================================================
# Shared machinery: von Neumann schemes, Poisson solvers, DST, projectors
# ===========================================================================

class Scheme(abc.ABC):
    """One explicit step of a 1D periodic linear PDE, plus its von Neumann
    amplification factor G(theta) = (one-step multiplier of e^{i j theta})."""

    name = "scheme"

    @abc.abstractmethod
    def step(self, q: np.ndarray) -> np.ndarray: ...

    @abc.abstractmethod
    def G(self, theta: np.ndarray) -> np.ndarray: ...

    def max_growth(self) -> float:
        th = np.linspace(0, 2 * np.pi, 2001)
        return float(np.max(np.abs(self.G(th))))


class FTCSAdvection(Scheme):
    name = "FTCS advection"

    def __init__(self, C: float):
        self.C = C

    def step(self, q):
        return q - 0.5 * self.C * (np.roll(q, -1) - np.roll(q, 1))

    def G(self, th):
        return 1 - 1j * self.C * np.sin(th)


class Upwind(Scheme):
    name = "upwind"

    def __init__(self, C: float):
        self.C = C

    def step(self, q):
        return q - self.C * (q - np.roll(q, 1))

    def G(self, th):
        return 1 - self.C * (1 - np.exp(-1j * th))


class LaxFriedrichs(Scheme):
    name = "Lax-Friedrichs"

    def __init__(self, C: float):
        self.C = C

    def step(self, q):
        qp, qm = np.roll(q, -1), np.roll(q, 1)
        return 0.5 * (qp + qm) - 0.5 * self.C * (qp - qm)

    def G(self, th):
        return np.cos(th) - 1j * self.C * np.sin(th)


class LaxWendroff(Scheme):
    name = "Lax-Wendroff"

    def __init__(self, C: float):
        self.C = C

    def step(self, q):
        qp, qm, C = np.roll(q, -1), np.roll(q, 1), self.C
        return q - 0.5 * C * (qp - qm) + 0.5 * C * C * (qp - 2 * q + qm)

    def G(self, th):
        C = self.C
        return 1 - 1j * C * np.sin(th) - C * C * (1 - np.cos(th))


class FTCSDiffusion(Scheme):
    name = "FTCS diffusion"

    def __init__(self, r: float):
        self.r = r                      # r = nu dt / dx^2

    def step(self, q):
        return q + self.r * (np.roll(q, -1) - 2 * q + np.roll(q, 1))

    def G(self, th):
        return 1 - 4 * self.r * np.sin(th / 2) ** 2 + 0j


def dst1(a: np.ndarray, axis: int) -> np.ndarray:
    """DST-I along `axis`: F_k = sum_j f_j sin(pi j k / (m+1)), j,k = 1..m,
    via one real FFT of the odd extension (length 2(m+1))."""
    a = np.moveaxis(a, axis, -1)
    m = a.shape[-1]
    z = np.zeros(a.shape[:-1] + (1,), dtype=a.dtype)
    ext = np.concatenate([z, a, z, -a[..., ::-1]], axis=-1)
    F = -np.fft.rfft(ext, axis=-1).imag[..., 1:m + 1] / 2
    return np.moveaxis(F, -1, axis)


def laplacian(u: np.ndarray, h: float) -> np.ndarray:
    """5-point Laplacian on the interior (boundary rows of the result = 0)."""
    L = np.zeros_like(u)
    L[1:-1, 1:-1] = (u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2]
                     - 4 * u[1:-1, 1:-1]) / (h * h)
    return L


def residual(u, f, h):
    r = np.zeros_like(u)
    r[1:-1, 1:-1] = f[1:-1, 1:-1] - laplacian(u, h)[1:-1, 1:-1]
    return r


class PoissonSolver(abc.ABC):
    """Solve lap_h(u) = f on an n x n grid (h = 1/(n-1)), u = 0 on the walls."""

    name = "solver"

    @abc.abstractmethod
    def solve(self, f: np.ndarray, h: float, tol: float = 1e-8,
              maxit: int = 100000) -> tuple[np.ndarray, int]: ...


class IterativeSolver(PoissonSolver):
    """Template: subclasses provide one sweep; the loop and the stopping
    test (relative residual in the 2-norm) are shared."""

    @abc.abstractmethod
    def sweep(self, u: np.ndarray, f: np.ndarray, h: float) -> np.ndarray: ...

    def solve(self, f, h, tol=1e-8, maxit=100000, u0=None):
        u = np.zeros_like(f) if u0 is None else u0.copy()
        r0 = np.linalg.norm(f[1:-1, 1:-1])
        for it in range(1, maxit + 1):
            u = self.sweep(u, f, h)
            if np.linalg.norm(residual(u, f, h)) <= tol * r0:
                return u, it
        return u, maxit


class Jacobi(IterativeSolver):
    name = "Jacobi"

    def sweep(self, u, f, h):
        new = u.copy()
        new[1:-1, 1:-1] = 0.25 * (u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:]
                                  + u[1:-1, :-2] - h * h * f[1:-1, 1:-1])
        return new


def _rb_masks(n):
    i, j = np.indices((n, n))
    red = ((i + j) % 2 == 0)
    red[0, :] = red[-1, :] = red[:, 0] = red[:, -1] = False
    black = ((i + j) % 2 == 1)
    black[0, :] = black[-1, :] = black[:, 0] = black[:, -1] = False
    return red, black


class RedBlackSOR(IterativeSolver):
    """Red-black ordering makes Gauss-Seidel vectorizable: all red points
    depend only on black neighbours and vice versa. omega = 1 is GS."""

    def __init__(self, omega: float | None = 1.0):
        self.omega = omega            # None -> optimal 2/(1 + sin(pi h))
        self.name = "Gauss-Seidel (red-black)" if omega == 1.0 else "SOR (red-black, optimal omega)"
        self._masks = {}

    def sweep(self, u, f, h):
        n = u.shape[0]
        if n not in self._masks:
            self._masks[n] = _rb_masks(n)
        w = self.omega if self.omega is not None else 2 / (1 + math.sin(math.pi * h))
        u = u.copy()
        for mask in self._masks[n]:
            gs = np.zeros_like(u)
            gs[1:-1, 1:-1] = 0.25 * (u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:]
                                     + u[1:-1, :-2] - h * h * f[1:-1, 1:-1])
            u[mask] += w * (gs[mask] - u[mask])
        return u


class Multigrid(IterativeSolver):
    """Geometric V(2,2)-cycle: red-black GS smoothing, full-weighting
    restriction, bilinear prolongation. Grids n = 2^k + 1."""

    name = "multigrid V(2,2)"

    def __init__(self, dtype=np.float64):
        self.smoother = RedBlackSOR(1.0)
        self.dtype = dtype

    def _restrict(self, r):
        n = (r.shape[0] - 1) // 2 + 1
        c = np.zeros((n, n), dtype=r.dtype)
        c[1:-1, 1:-1] = (4 * r[2:-2:2, 2:-2:2]
                         + 2 * (r[1:-3:2, 2:-2:2] + r[3:-1:2, 2:-2:2]
                                + r[2:-2:2, 1:-3:2] + r[2:-2:2, 3:-1:2])
                         + r[1:-3:2, 1:-3:2] + r[1:-3:2, 3:-1:2]
                         + r[3:-1:2, 1:-3:2] + r[3:-1:2, 3:-1:2]) / 16
        return c

    def _prolong(self, e):
        n = 2 * (e.shape[0] - 1) + 1
        f = np.zeros((n, n), dtype=e.dtype)
        f[::2, ::2] = e
        f[1::2, ::2] = 0.5 * (e[:-1, :] + e[1:, :])
        f[::2, 1::2] = 0.5 * (e[:, :-1] + e[:, 1:])
        f[1::2, 1::2] = 0.25 * (e[:-1, :-1] + e[1:, :-1] + e[:-1, 1:] + e[1:, 1:])
        return f

    def vcycle(self, u, f, h):
        if u.shape[0] == 3:
            u = u.copy()
            u[1, 1] = -h * h * f[1, 1] / 4
            return u
        for _ in range(2):
            u = self.smoother.sweep(u, f, h)
        rc = self._restrict(residual(u, f, h))
        ec = self.vcycle(np.zeros_like(rc), rc, 2 * h)
        u = u + self._prolong(ec)
        for _ in range(2):
            u = self.smoother.sweep(u, f, h)
        return u

    def sweep(self, u, f, h):
        return self.vcycle(u.astype(self.dtype), f.astype(self.dtype), self.dtype(h))


class DSTDirect(PoissonSolver):
    """Exact solve of the 5-point system: the DST-I diagonalizes the
    Dirichlet Laplacian (its eigenvectors are the chain's normal modes)."""

    name = "DST direct"

    def solve(self, f, h, tol=0.0, maxit=1):
        n = f.shape[0]
        m = n - 2
        k = np.arange(1, m + 1)
        lam1 = -(4 / h ** 2) * np.sin(np.pi * k / (2 * (m + 1))) ** 2
        lam = lam1[:, None] + lam1[None, :]
        F = dst1(dst1(f[1:-1, 1:-1], 0), 1)
        u = np.zeros_like(f)
        u[1:-1, 1:-1] = dst1(dst1(F / lam, 0), 1) * (2 / (m + 1)) ** 2
        return u, 1


class Projector(abc.ABC):
    """Helmholtz-Hodge projection on a periodic n x n grid of spacing dx:
    returns the divergence-free part of (u, v) w.r.t. this projector's own
    discrete divergence."""

    name = "projector"

    def __init__(self, n: int, dx: float):
        self.n, self.dx = n, dx
        k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
        self.KX, self.KY = np.meshgrid(k, k)

    @abc.abstractmethod
    def symbols(self) -> tuple[np.ndarray, np.ndarray]:
        """Fourier symbols (i*dx_symbol, i*dy_symbol) of the derivative."""

    def divergence(self, u, v):
        sx, sy = self.symbols()
        return np.real(np.fft.ifft2(sx * np.fft.fft2(u) + sy * np.fft.fft2(v)))

    def project(self, u, v):
        sx, sy = self.symbols()
        uh, vh = np.fft.fft2(u), np.fft.fft2(v)
        lap = sx * sx + sy * sy                      # symbol of div(grad)
        div = sx * uh + sy * vh
        ph = np.zeros_like(uh)
        nz = np.abs(lap) > 1e-12
        ph[nz] = div[nz] / lap[nz]
        return (np.real(np.fft.ifft2(uh - sx * ph)),
                np.real(np.fft.ifft2(vh - sy * ph)))


class SpectralProjector(Projector):
    """i k symbols, with the Nyquist wavenumber's derivative set to zero:
    d/dx of the real mode (-1)^j has no real representation on the grid."""

    name = "spectral"

    def symbols(self):
        nyq = np.isclose(np.abs(self.KX), np.pi / self.dx)
        kx = np.where(nyq, 0.0, self.KX)
        ky = np.where(np.isclose(np.abs(self.KY), np.pi / self.dx), 0.0, self.KY)
        return 1j * kx, 1j * ky


class NaiveSpectralProjector(Projector):
    """i k symbols including the Nyquist wavenumber: looks right, is not."""

    name = "spectral, naive Nyquist"

    def symbols(self):
        return 1j * self.KX, 1j * self.KY


class CentralProjector(Projector):
    name = "central-difference"

    def symbols(self):
        dx = self.dx
        return 1j * np.sin(self.KX * dx) / dx, 1j * np.sin(self.KY * dx) / dx


# ===========================================================================
# §1  Discrete fluids: upwind's modified equation, measured exactly
# ===========================================================================

def ex1_discrete():
    n, L, c, C = 200, 1.0, 1.0, 0.5             # the course's Chapter 1 setup
    dx = L / n
    dt = C * dx / c
    steps = int(0.5 / dt)
    x = np.arange(n) * dx
    q = np.exp(-((x - 0.3) / 0.05) ** 2)

    def moments(q, centre):
        # periodic-aware: measure positions relative to the expected centre
        xr = (x - centre + L / 2) % L - L / 2
        m0 = q.sum()
        mu = centre + (xr * q).sum() / m0
        return m0, mu, ((xr - (mu - centre)) ** 2 * q).sum() / m0

    m0, mu0, var0 = moments(q, 0.3)
    sch = Upwind(C)
    for _ in range(steps):
        q = sch.step(q)
    t = steps * dt
    m1, mu1, var1 = moments(q, 0.3 + c * t)
    D_num = c * dx * (1 - C) / 2
    print(f"upwind, N={n}, C={C}, t={t}: mass {m0:.12f} -> {m1:.12f}")
    print(f"  mean   {mu0:.12f} -> {mu1:.12f}   (exact shift c t = {c * t})")
    print(f"  var    {var0:.6e} -> {var1:.6e}   (predicted var0 + 2 D_num t = {var0 + 2 * D_num * t:.6e})")
    print(f"  numerical diffusivity D_num = c dx (1 - C)/2 = {D_num:.3e} "
          f"-> numerical Reynolds number c L / D_num = {c * L / D_num:.0f}")
    print(f"  peak height {q.max():.4f} (Gaussian theory sqrt(var0/var1) = {math.sqrt(var0 / var1):.4f})")
    check("upwind conserves mass exactly", abs(m1 - m0) < 1e-12)
    check("mean moves at exactly c (no phase error in the first moment)", abs(mu1 - mu0 - c * t) < 1e-12)
    check("variance grows by exactly 2 D_num t (modified equation)", abs(var1 - var0 - 2 * D_num * t) < 1e-12)
    q = np.exp(-((x - 0.3) / 0.05) ** 2)
    exact = Upwind(1.0)
    for _ in range(100):
        q = exact.step(q)
    check("C = 1 upwind is an exact shift (D_num = 0), up to roundoff",
          np.max(np.abs(q - np.roll(np.exp(-((x - 0.3) / 0.05) ** 2), 100))) < 1e-15)


# ===========================================================================
# §2  The cost of pure Python: boxing, measured in bytes
# ===========================================================================

def ex2_interpreter():
    n = 128
    lst = [float(i) for i in range(n * n)]
    arr = np.arange(n * n, dtype=np.float64)
    per_list = (sys.getsizeof(lst) + sum(sys.getsizeof(v) for v in lst)) / (n * n)
    per_arr = arr.nbytes / (n * n)
    print(f"bytes per cell: Python list of floats {per_list:.1f}, NumPy float64 {per_arr:.0f}")
    print(f"  sys.getsizeof(1.0) = {sys.getsizeof(1.0)} (refcount + type pointer + double)")
    check("a boxed float costs 24 bytes + an 8-byte pointer (4x NumPy)", 31.9 < per_list < 32.6)

    field = [[math.sin(0.1 * i) * math.cos(0.1 * j) for j in range(n)] for i in range(n)]
    F = np.array(field)

    def loops():
        out = [[0.0] * n for _ in range(n)]
        for i in range(1, n - 1):
            fi, fp, fm, oi = field[i], field[i + 1], field[i - 1], out[i]
            for j in range(1, n - 1):
                oi[j] = fp[j] + fm[j] + fi[j + 1] + fi[j - 1] - 4.0 * fi[j]
        return out

    def vec():
        return F[2:, 1:-1] + F[:-2, 1:-1] + F[1:-1, 2:] + F[1:-1, :-2] - 4.0 * F[1:-1, 1:-1]

    cells = (n - 2) ** 2
    t_loop, t_vec = best_ms(loops, 3), best_ms(vec, 20)
    print(f"5-point Laplacian {n}x{n} (one run): loops {t_loop:.2f} ms = {1e6 * t_loop / cells:.0f} ns/cell, "
          f"NumPy {t_vec:.3f} ms = {1e6 * t_vec / cells:.2f} ns/cell")
    check("loop and vectorized stencils agree to the last bit",
          np.array_equal(np.array(loops())[1:-1, 1:-1], vec()))


# ===========================================================================
# §3  Vectorization: a stencil is a convolution; its symbol is exact
# ===========================================================================

def ex3_vectorization():
    n, dx = 64, 1.0 / 64
    x = np.arange(n) * dx
    X, Y = np.meshgrid(x, x)
    worst = 0.0
    for (mx, my) in [(1, 0), (3, 5), (16, 7), (32, 32)]:
        kx, ky = 2 * np.pi * mx, 2 * np.pi * my
        mode = np.exp(1j * (kx * X + ky * Y))
        lap = (np.roll(mode, 1, 0) + np.roll(mode, -1, 0) + np.roll(mode, 1, 1)
               + np.roll(mode, -1, 1) - 4 * mode) / dx ** 2
        sym = -(4 / dx ** 2) * (np.sin(kx * dx / 2) ** 2 + np.sin(ky * dx / 2) ** 2)
        worst = max(worst, float(np.max(np.abs(lap - sym * mode))) / abs(sym))
        print(f"  mode ({mx:2d},{my:2d}): 5-point symbol {sym:12.3f}   exact -|k|^2 = {-(kx * kx + ky * ky):12.3f}"
              f"   ratio {sym / -(kx * kx + ky * ky):.4f}")
    check("Fourier modes are eigenvectors of the stencil with the modified symbol", worst < 1e-12)

    # temporaries: each binary op allocates a full-size result
    a = np.random.default_rng(0).standard_normal((1024, 1024))
    tracemalloc.start()
    _ = a[2:, 1:-1] + a[:-2, 1:-1] + a[1:-1, 2:] + a[1:-1, :-2] - 4.0 * a[1:-1, 1:-1]
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    out = np.empty((1022, 1022))
    tracemalloc.start()
    np.add(a[2:, 1:-1], a[:-2, 1:-1], out=out)
    out += a[1:-1, 2:]
    out += a[1:-1, :-2]
    out -= 4.0 * a[1:-1, 1:-1]
    _, peak2 = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    one = 1022 * 1022 * 8
    print(f"stencil expression peak extra memory: {peak / one:.2f} arrays; "
          f"with out=/in-place: {peak2 / one:.2f} arrays")
    check("in-place accumulation needs at most one temporary", peak2 <= 1.05 * one)


# ===========================================================================
# §4  dtypes: promotion rules, and where float32 stops converging
# ===========================================================================

def ex4_dtypes():
    a = np.ones(4, np.float32)
    cases = {
        "a32 * 4.0 (Python float)": (a * 4.0).dtype,
        "a32 * np.float32(4)": (a * np.float32(4)).dtype,
        "a32 * np.float64(4)": (a * np.float64(4)).dtype,
        "a32 * float64 array": (a * np.ones(4)).dtype,
    }
    for k, v in cases.items():
        print(f"  {k:28s} -> {v}")
    check("NumPy 2 (NEP 50): a bare Python float does NOT promote float32",
          cases["a32 * 4.0 (Python float)"] == np.float32)
    check("... but a float64 array (or np.float64 scalar) does",
          cases["a32 * float64 array"] == np.float64 and cases["a32 * np.float64(4)"] == np.float64)

    n = 129
    h = 1 / (n - 1)
    x = np.linspace(0, 1, n)
    X, Y = np.meshgrid(x, x)
    f = np.exp(X * Y) * np.sin(3 * X)            # a generic smooth source
    f[0, :] = f[-1, :] = f[:, 0] = f[:, -1] = 0
    r0 = np.linalg.norm(f)
    hist = {}
    for dt in (np.float32, np.float64):
        mg = Multigrid(dtype=dt)
        u = np.zeros_like(f, dtype=dt)
        res = []
        for _ in range(14):
            u = mg.sweep(u, f, h)
            res.append(np.linalg.norm(residual(u.astype(np.float64), f, h)) / r0)
        hist[dt.__name__] = res
    # mixed precision: float32 V-cycles on the error equation, float64 residuals
    mg32 = Multigrid(dtype=np.float32)
    u = np.zeros_like(f)
    mixed = []
    for _ in range(14):
        r = residual(u, f, h)
        e = mg32.sweep(np.zeros_like(r, dtype=np.float32), r.astype(np.float32), h)
        u = u + e.astype(np.float64)
        mixed.append(np.linalg.norm(residual(u, f, h)) / r0)
    print("multigrid relative residual per V-cycle (129x129):")
    print("  cycle   float32      float64      mixed (f32 cycles + f64 residual)")
    for i in (0, 3, 6, 9, 13):
        print(f"  {i + 1:5d}   {hist['float32'][i]:.2e}     {hist['float64'][i]:.2e}     {mixed[i]:.2e}")
    check("float32 stalls above 1e-8 (unit roundoff 6e-8 times conditioning)", hist["float32"][-1] > 1e-8)
    check("float64 reaches 1e-12", hist["float64"][-1] < 1e-12)
    check("mixed-precision iterative refinement reaches float64 accuracy", mixed[-1] < 1e-12)


# ===========================================================================
# §5  Views, copies, in-place: measured with tracemalloc
# ===========================================================================

def ex5_views():
    n = 512
    u = np.random.default_rng(1).standard_normal((n, n))
    buf = np.empty_like(u)

    def peak_of(fn):
        tracemalloc.start()
        fn()
        _, pk = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        return pk

    p_alloc = peak_of(lambda: u * 0.5)
    p_out = peak_of(lambda: np.multiply(u, 0.5, out=buf))
    p_inplace = peak_of(lambda: buf.__imul__(0.5))
    print(f"peak allocation: u*0.5 {p_alloc / 1e6:.3f} MB, multiply(out=) {p_out} B, "
          f"buf *= 0.5 {p_inplace} B   (array = {u.nbytes / 1e6:.3f} MB)")
    check("u * 0.5 allocates one full array", abs(p_alloc - u.nbytes) < 4096)
    check("out= and in-place allocate (almost) nothing", p_out < 1024 and p_inplace < 1024)
    halo = u[0, :]
    fancy = u[[0], :]
    print(f"u[0,:] shares memory: {np.shares_memory(u, halo)}; u[[0],:] shares memory: "
          f"{np.shares_memory(u, fancy)}; strides of u.T: {u.T.strides}")
    check("basic slices are views, fancy indexing copies",
          np.shares_memory(u, halo) and not np.shares_memory(u, fancy))


# ===========================================================================
# §6  Von Neumann analysis of the toolbox schemes
# ===========================================================================

def ex6_von_neumann():
    n = 64
    j = np.arange(n)
    print("max_theta |G(theta)| (stable iff <= 1):")
    print("   scheme            C or r = 0.25    0.5     1.0     1.2")
    families = [FTCSAdvection, Upwind, LaxFriedrichs, LaxWendroff]
    for fam in families:
        row = [fam(C).max_growth() for C in (0.25, 0.5, 1.0, 1.2)]
        print(f"   {fam.name:16s}  {row[0]:.4f}   {row[1]:.4f}  {row[2]:.4f}  {row[3]:.4f}")
    row = [FTCSDiffusion(r).max_growth() for r in (0.25, 0.5, 0.55, 1.0)]
    print(f"   {'FTCS diffusion':16s}  r = 0.25: {row[0]:.4f}, 0.5: {row[1]:.4f}, 0.55: {row[2]:.4f}, 1.0: {row[3]:.4f}")
    check("FTCS advection is unconditionally unstable", FTCSAdvection(0.25).max_growth() > 1)
    check("upwind / LF / LW stable for C <= 1, unstable for C = 1.2",
          all(f(C).max_growth() <= 1 + 1e-12 for f in families[1:] for C in (0.25, 0.5, 1.0))
          and all(f(1.2).max_growth() > 1 for f in families[1:]))
    check("FTCS diffusion stable iff r <= 1/2 (1D)",
          FTCSDiffusion(0.5).max_growth() <= 1 + 1e-12 and FTCSDiffusion(0.55).max_growth() > 1)

    # Every scheme multiplies each Fourier mode by exactly G(theta).
    worst = 0.0
    for sch in (FTCSAdvection(0.5), Upwind(0.7), LaxFriedrichs(0.7), LaxWendroff(0.7), FTCSDiffusion(0.3)):
        for m in (1, 5, 17, 32):
            th = 2 * np.pi * m / n
            mode = np.exp(1j * th * j)
            worst = max(worst, float(np.max(np.abs(sch.step(mode) - sch.G(th) * mode))))
    print(f"max |step(mode) - G mode| over 5 schemes x 4 modes = {worst:.1e}")
    check("step(e^{ij theta}) == G(theta) e^{ij theta} for every scheme", worst < 1e-13)

    # Numerical diffusivity from the small-theta limit of |G|.
    print("numerical diffusivity D_num (units dx^2/dt) from -ln|G(theta)|/theta^2 at theta = 1e-3:")
    C = 0.5
    th = 1e-3
    for sch, formula in ((Upwind(C), C * (1 - C) / 2), (LaxFriedrichs(C), (1 - C * C) / 2),
                         (LaxWendroff(C), 0.0)):
        D = -math.log(abs(sch.G(th))) / th ** 2
        print(f"   {sch.name:16s} measured {D:.6f}   modified equation {formula:.6f}")
        check(f"{sch.name}: D_num matches the modified equation", abs(D - formula) < 1e-6)

    # 2D upwind: stable iff cx + cy <= 1 (worst mode theta = (pi, pi)).
    G2 = lambda cx, cy: abs(1 - 2 * cx - 2 * cy)
    print(f"2D upwind |G(pi,pi)|: cx=0.4, cy=0.2 -> {G2(0.4, 0.2):.2f}; cx=0.6, cy=0.6 -> {G2(0.6, 0.6):.2f}")
    check("2D upwind needs cx + cy <= 1 (each <= 1 is not enough)", G2(0.6, 0.6) > 1 >= G2(0.4, 0.2))

    # The course's Ch6 diffusion check: Neumann-copy BC vs Dirichlet.
    nn = 64
    dx = 1.0 / (nn - 1)
    xx = np.linspace(0, 1, nn)
    X, Y = np.meshgrid(xx, xx)
    q0 = np.sin(np.pi * X) * np.sin(np.pi * Y)
    nu = 0.1
    dt = 0.2 * dx * dx / nu
    steps = int(0.05 / dt)
    r = nu * dt / dx ** 2
    qc, qd = q0.copy(), q0.copy()
    for _ in range(steps):
        qc = course.diffuse_ftcs(qc, nu, dt, dx)
        qd[1:-1, 1:-1] = qd[1:-1, 1:-1] + r * (qd[2:, 1:-1] + qd[:-2, 1:-1] + qd[1:-1, 2:]
                                               + qd[1:-1, :-2] - 4 * qd[1:-1, 1:-1])
    t = steps * dt
    G = 1 - 8 * r * math.sin(math.pi * dx / 2) ** 2
    cont = math.exp(-2 * math.pi ** 2 * nu * t)
    inner = (slice(4, -4), slice(4, -4))
    rel = lambda q, ref: float(np.linalg.norm(q[inner] - ref[inner]) / np.linalg.norm(ref[inner]))
    print(f"course Ch6 (Neumann copy):  rel err vs continuum = {rel(qc, q0 * cont):.3f}")
    print(f"Dirichlet walls:            rel err vs continuum = {rel(qd, q0 * cont):.2e}, "
          f"vs discrete G^n = {rel(qd, q0 * G ** steps):.1e}")
    check("with the right BC, FTCS reproduces G^n to roundoff", rel(qd, q0 * G ** steps) < 1e-12)
    check("... and the continuum to O(dx^2), 100x better than the Neumann-copy run",
          rel(qd, q0 * cont) * 100 < rel(qc, q0 * cont))


# ===========================================================================
# §7  Elliptic solvers: spectral radius, iteration counts, multigrid
# ===========================================================================

def ex7_elliptic():
    # The course's own Chapter 7 numbers, predicted.
    n = 65
    h = 1 / (n - 1)
    x = np.linspace(0, 1, n)
    X, Y = np.meshgrid(x, x)
    p_ex = np.sin(np.pi * X) * np.sin(np.pi * Y)
    rhs = -2 * np.pi ** 2 * p_ex
    rhoJ = math.cos(math.pi * h)
    pj = course.jacobi_poisson(np.zeros((n, n)), rhs, h, 2500)
    pg = course.gauss_seidel_poisson(np.zeros((n, n)), rhs, h, 200)
    ej = float(np.linalg.norm(pj - p_ex) / np.linalg.norm(p_ex))
    eg = float(np.linalg.norm(pg - p_ex) / np.linalg.norm(p_ex))
    disc = 2 * np.pi ** 2 / ((8 / h ** 2) * math.sin(math.pi * h / 2) ** 2) - 1
    print(f"course Ch7, 65x65: rho_J = cos(pi h) = {rhoJ:.6f}, rho_GS = rho_J^2 = {rhoJ ** 2:.6f}")
    print(f"  Jacobi 2500 its: err {ej:.4e}  predicted rho_J^2500 - disc = {rhoJ ** 2500 - disc:.4e}")
    print(f"  GS      200 its: err {eg:.4e}  predicted rho_GS^200 - disc = {rhoJ ** 400 - disc:.4e}")
    print(f"  discretization floor (2 pi^2 / lambda_h - 1) = {disc:.3e}")
    check("course's Jacobi error = rho_J^k to 1e-4", abs(ej - (rhoJ ** 2500 - disc)) < 1e-4)
    check("course's GS error = rho_J^(2k) to 1e-3 (GS is non-normal: a short transient)",
          abs(eg - (rhoJ ** 400 - disc)) < 1e-3)

    # Iterations to 1e-8 relative residual, per solver and grid.
    print("iterations to reach ||r|| <= 1e-8 ||f|| (generic smooth source):")
    print("   solver                          n=17     n=33     n=65    n=129    n=257")
    solvers = [Jacobi(), RedBlackSOR(1.0), RedBlackSOR(None), Multigrid()]
    its = {}
    for s in solvers:
        row = []
        for n in (17, 33, 65, 129, 257):
            if (isinstance(s, Jacobi) and n > 65) or (isinstance(s, RedBlackSOR) and s.omega == 1.0 and n > 65) \
                    or (isinstance(s, RedBlackSOR) and n > 129):
                row.append(None)
                continue
            hh = 1 / (n - 1)
            xx = np.linspace(0, 1, n)
            XX, YY = np.meshgrid(xx, xx)
            f = np.exp(XX * YY) * np.sin(3 * XX)
            f[0, :] = f[-1, :] = f[:, 0] = f[:, -1] = 0
            _, k = s.solve(f, hh, tol=1e-8)
            row.append(k)
        its[s.name] = row
        print(f"   {s.name:30s}" + "".join(f"{k:9d}" if k else "        -" for k in row))
    jac = its["Jacobi"]
    pred = [math.log(1e8) / -math.log(math.cos(math.pi / (n - 1))) for n in (17, 33, 65)]
    print(f"   Jacobi prediction ln(1e8)/-ln(rho_J):  " + "  ".join(f"{p:7.0f}" for p in pred))
    check("Jacobi iterations x4 per grid doubling (O(n^2))", 3.6 < jac[2] / jac[1] < 4.4)
    gs = its["Gauss-Seidel (red-black)"]
    check("Gauss-Seidel needs half of Jacobi's iterations", all(abs(g / j - 0.5) < 0.05 for g, j in zip(gs[:3], jac[:3])))
    sor = its["SOR (red-black, optimal omega)"]
    check("optimal SOR iterations x2 per doubling (O(n))", 1.6 < sor[4 - 1] / sor[3 - 1] < 2.4)
    mg = its["multigrid V(2,2)"]
    check("multigrid iterations independent of n (O(1) cycles)", max(mg) - min(mg) <= 2)

    # Multigrid's convergence factor per cycle and the DST direct solution.
    n = 129
    hh = 1 / (n - 1)
    xx = np.linspace(0, 1, n)
    XX, YY = np.meshgrid(xx, xx)
    f = np.exp(XX * YY) * np.sin(3 * XX)
    f[0, :] = f[-1, :] = f[:, 0] = f[:, -1] = 0
    ud, _ = DSTDirect().solve(f, hh)
    mgs = Multigrid()
    u = np.zeros_like(f)
    res = [np.linalg.norm(f)]
    for _ in range(8):
        u = mgs.sweep(u, f, hh)
        res.append(np.linalg.norm(residual(u, f, hh)))
    factors = [res[i + 1] / res[i] for i in range(8)]
    print("multigrid residual reduction per V-cycle (n=129): " + " ".join(f"{q:.3f}" for q in factors))
    print(f"  |u_MG - u_DST|_max after 8 cycles = {np.max(np.abs(u - ud)):.1e}; "
          f"DST residual = {np.linalg.norm(residual(ud, f, hh)) / np.linalg.norm(f):.1e}")
    check("V(2,2) contracts the residual by > 10x per cycle", max(factors[1:]) < 0.1)
    check("DST direct solve is exact for the 5-point system", np.linalg.norm(residual(ud, f, hh)) / np.linalg.norm(f) < 1e-12)

    # Smoothing factor of weighted Jacobi (why multigrid works).
    th = np.linspace(-np.pi, np.pi, 801)
    TX, TY = np.meshgrid(th, th)
    high = (np.abs(TX) >= np.pi / 2) | (np.abs(TY) >= np.pi / 2)
    mu = lambda w: float(np.max(np.abs(1 - w * (np.sin(TX / 2) ** 2 + np.sin(TY / 2) ** 2))[high]))
    print(f"weighted-Jacobi smoothing factor on high frequencies: omega=1: {mu(1.0):.3f}, omega=4/5: {mu(0.8):.3f}")
    check("plain Jacobi does not smooth (mu = 1); omega = 4/5 gives mu = 3/5",
          abs(mu(1.0) - 1) < 1e-12 and abs(mu(0.8) - 0.6) < 1e-12)


# ===========================================================================
# §8  Spectral Poisson: exponential vs algebraic convergence, solvability
# ===========================================================================

def periodic_poisson(rhs, dx, symbol: str):
    n = rhs.shape[0]
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    KX, KY = np.meshgrid(k, k)
    if symbol == "spectral":
        lam = -(KX ** 2 + KY ** 2)
    else:                                   # the 5-point FD stencil, solved exactly
        lam = -(4 / dx ** 2) * (np.sin(KX * dx / 2) ** 2 + np.sin(KY * dx / 2) ** 2)
    R = np.fft.fft2(rhs)
    P = np.zeros_like(R)
    P[lam != 0] = R[lam != 0] / lam[lam != 0]
    return np.real(np.fft.ifft2(P))


def ex8_spectral():
    # u = exp(sin x + cos y) on [0, 2 pi)^2: smooth, periodic, not an eigenmode
    print("lap u = f, u = exp(sin x + cos y), relative max error:")
    print("    N    spectral      5-point FD    course spectral_poisson_periodic")
    errs = {}
    for N in (8, 16, 32, 64):
        dx = 2 * np.pi / N
        x = np.arange(N) * dx
        X, Y = np.meshgrid(x, x)
        u = np.exp(np.sin(X) + np.cos(Y))
        f = u * (np.cos(X) ** 2 - np.sin(X) + np.sin(Y) ** 2 - np.cos(Y))
        u0 = u - u.mean()
        es = float(np.max(np.abs(periodic_poisson(f, dx, "spectral") - u0)) / np.max(np.abs(u0)))
        ef = float(np.max(np.abs(periodic_poisson(f, dx, "fd") - u0)) / np.max(np.abs(u0)))
        ec = float(np.max(np.abs(course.spectral_poisson_periodic(f, dx) - u0)) / np.max(np.abs(u0)))
        errs[N] = (es, ef, ec)
        print(f"  {N:3d}    {es:.2e}      {ef:.2e}      {ec:.2e}")
    check("spectral error decays exponentially (N=32 -> 1e-13)", errs[32][0] < 1e-12)
    check("FD error decays as h^2 (ratio ~4 per doubling)", 3.8 < errs[32][1] / errs[64][1] < 4.2)
    check("the course's rfft2 solver equals the spectral solve", errs[64][2] < 1e-12)

    # Solvability: the k = 0 mode. A source with nonzero mean has no periodic solution.
    N = 32
    dx = 2 * np.pi / N
    x = np.arange(N) * dx
    X, Y = np.meshgrid(x, x)
    f = np.cos(X) + 0.1
    p = course.spectral_poisson_periodic(f, dx)
    res = laplacian_periodic_spectral(p, dx) - f
    print(f"source with mean 0.1: residual of the returned solution = {np.max(np.abs(res)):.3f} "
          f"(= the dropped mean); after subtracting the mean: "
          f"{np.max(np.abs(res + 0.1)):.1e}")
    check("the solver silently solves lap p = f - mean(f)", abs(np.max(np.abs(res)) - 0.1) < 1e-12)

    # Dirichlet DST: the course's Ch7 discretization floor.
    n = 65
    h = 1 / (n - 1)
    xx = np.linspace(0, 1, n)
    XX, YY = np.meshgrid(xx, xx)
    pe = np.sin(np.pi * XX) * np.sin(np.pi * YY)
    pd, _ = DSTDirect().solve(-2 * np.pi ** 2 * pe, h)
    e = float(np.linalg.norm(pd - pe) / np.linalg.norm(pe))
    print(f"DST direct solve of the course's Ch7 problem: rel err {e:.4e} "
          f"(pi^2 h^2/12 = {np.pi ** 2 * h ** 2 / 12:.4e}) in one call")
    check("DST solve hits the O(h^2) floor that Jacobi converges to", abs(e - np.pi ** 2 * h ** 2 / 12) < 1e-6)

    t_dst = best_ms(lambda: DSTDirect().solve(-2 * np.pi ** 2 * pe, h), 5)
    t_jac = best_ms(lambda: course.jacobi_poisson(np.zeros((n, n)), -2 * np.pi ** 2 * pe, h, 2500), 2)
    print(f"  (one run) DST {t_dst:.2f} ms vs course Jacobi 2500 its {t_jac:.1f} ms")


def laplacian_periodic_spectral(p, dx):
    n = p.shape[0]
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    KX, KY = np.meshgrid(k, k)
    return np.real(np.fft.ifft2(-(KX ** 2 + KY ** 2) * np.fft.fft2(p)))


# ===========================================================================
# §9  Helmholtz-Hodge projection and a spectral Navier-Stokes solver
# ===========================================================================

class SpectralNS2D:
    """Periodic 2D incompressible NS: u_t + P[(u.grad)u] = nu lap u.
    Pseudo-spectral, 2/3 dealiasing, integrating-factor RK4."""

    def __init__(self, n: int, L: float, nu: float):
        self.n, self.L, self.nu = n, L, nu
        k = 2 * np.pi / L * np.fft.fftfreq(n, d=1.0 / n)
        self.KX, self.KY = np.meshgrid(k, k)
        self.K2 = self.KX ** 2 + self.KY ** 2
        self.K2inv = np.where(self.K2 > 0, 1 / np.where(self.K2 > 0, self.K2, 1), 0)
        kmax = np.max(np.abs(k))
        self.mask = (np.abs(self.KX) < 2 / 3 * kmax) & (np.abs(self.KY) < 2 / 3 * kmax)

    def project(self, uh, vh):
        div = self.KX * uh + self.KY * vh
        return uh - self.KX * div * self.K2inv, vh - self.KY * div * self.K2inv

    def nonlinear(self, uh, vh):
        u, v = np.real(np.fft.ifft2(uh)), np.real(np.fft.ifft2(vh))
        ux, uy = np.real(np.fft.ifft2(1j * self.KX * uh)), np.real(np.fft.ifft2(1j * self.KY * uh))
        vx, vy = np.real(np.fft.ifft2(1j * self.KX * vh)), np.real(np.fft.ifft2(1j * self.KY * vh))
        nu_h = -np.fft.fft2(u * ux + v * uy) * self.mask
        nv_h = -np.fft.fft2(u * vx + v * vy) * self.mask
        return self.project(nu_h, nv_h)

    def step(self, uh, vh, dt):
        E, E2 = np.exp(-self.nu * self.K2 * dt), np.exp(-self.nu * self.K2 * dt / 2)
        a = self.nonlinear(uh, vh)
        b = self.nonlinear(E2 * (uh + dt / 2 * a[0]), E2 * (vh + dt / 2 * a[1]))
        c = self.nonlinear(E2 * uh + dt / 2 * b[0], E2 * vh + dt / 2 * b[1])
        d = self.nonlinear(E * uh + dt * E2 * c[0], E * vh + dt * E2 * c[1])
        return tuple(E * w + dt / 6 * (E * aa + 2 * E2 * (bb + cc) + dd)
                     for w, aa, bb, cc, dd in zip((uh, vh), a, b, c, d))

    def energy(self, uh, vh):
        return 0.5 * float(np.sum(np.abs(uh) ** 2 + np.abs(vh) ** 2)) / self.n ** 4

    def enstrophy(self, uh, vh):
        wh = 1j * self.KX * vh - 1j * self.KY * uh
        return 0.5 * float(np.sum(np.abs(wh) ** 2)) / self.n ** 4


def ex9_projection():
    n = 64
    dx = 1.0 / n
    x = np.arange(n) * dx
    X, Y = np.meshgrid(x, x)
    tp = 2 * np.pi
    # solenoidal part from a streamfunction, gradient part from a potential,
    # both differentiated spectrally (exact for these trigonometric fields)
    psi = np.sin(tp * X) * np.cos(2 * tp * Y) + 0.5 * np.cos(3 * tp * X + tp * Y)
    phi = np.cos(tp * X) * np.sin(tp * Y) + 0.3 * np.sin(2 * tp * (X + Y))
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    KX, KY = np.meshgrid(k, k)
    d = lambda f, K: np.real(np.fft.ifft2(1j * K * np.fft.fft2(f)))
    ws_u, ws_v = d(psi, KY), -d(psi, KX)
    g_u, g_v = d(phi, KX), d(phi, KY)
    u, v = ws_u + g_u, ws_v + g_v
    S = SpectralProjector(n, dx)
    pu, pv = S.project(u, v)
    rec = max(np.max(np.abs(pu - ws_u)), np.max(np.abs(pv - ws_v)))
    p2u, p2v = S.project(pu, pv)
    idem = max(np.max(np.abs(p2u - pu)), np.max(np.abs(p2v - pv)))
    nrm = lambda a, b: float(np.sum(a * a + b * b))
    pyth = abs(nrm(u, v) - nrm(pu, pv) - nrm(u - pu, v - pv)) / nrm(u, v)
    inner = float(np.sum(pu * (u - pu) + pv * (v - pv))) / nrm(u, v)
    print(f"Helmholtz-Hodge on a mixed field: |P u - w|_max = {rec:.1e}, |P(Pu) - Pu| = {idem:.1e}")
    print(f"  <Pu, (I-P)u>/|u|^2 = {inner:.1e}, Pythagoras defect = {pyth:.1e}")
    check("spectral projection recovers the solenoidal part exactly", rec < 1e-10)
    check("P is idempotent and orthogonal (P^2 = P, <Pu,(I-P)u> = 0)", idem < 1e-10 and abs(inner) < 1e-14)

    # Projection consistency: which divergence is zero?
    rng = np.random.default_rng(5)
    ru, rv = rng.standard_normal((n, n)), rng.standard_normal((n, n))
    C = CentralProjector(n, dx)
    print("random field, max|div| after projection, measured by each discrete divergence:")
    print("   projector                 spectral div    central div")
    out = {}
    for P in (S, NaiveSpectralProjector(n, dx), C):
        qu, qv = P.project(ru, rv)
        out[P.name] = (np.max(np.abs(S.divergence(qu, qv))), np.max(np.abs(C.divergence(qu, qv))))
        print(f"   {P.name:25s} {out[P.name][0]:.2e}        {out[P.name][1]:.2e}")
    cu, cv = course.project_spectral(ru, rv, dx)
    course_central = float(np.max(np.abs(course.divergence(cu, cv, dx))))
    course_spec = float(np.max(np.abs(S.divergence(cu, cv))))
    print(f"   course project_spectral   {course_spec:.2e}        {course_central:.2e}   (course divergence())")
    check("each projector zeroes ITS OWN divergence to roundoff",
          out["spectral"][0] < 1e-9 and out["central-difference"][1] < 1e-9)
    check("... but not the other one (course's 1e-30 came from a pure-gradient test field)",
          out["spectral"][1] > 1.0 and course_central > 1.0)
    check("Nyquist pitfall: i*k at k = pi/dx leaves O(1) divergence; zeroing it (and the course's fix) works",
          out["spectral, naive Nyquist"][0] > 1.0 and course_spec < 1e-9)
    chk = (-1.0) ** (np.arange(n)[:, None] + np.arange(n)[None, :])
    print(f"checkerboard p = (-1)^(i+j): |central grad p|_max = "
          f"{np.max(np.abs(np.roll(chk, -1, 1) - np.roll(chk, 1, 1))) / (2 * dx):.1e}")
    check("the central-difference gradient cannot see a checkerboard (spurious pressure mode)",
          np.max(np.abs(np.roll(chk, -1, 1) - np.roll(chk, 1, 1))) == 0)

    # Taylor-Green: an exact NS solution. The nonlinear term is a pure gradient.
    nu = 0.05
    ns = SpectralNS2D(32, 2 * np.pi, nu)
    xg = np.arange(32) * 2 * np.pi / 32
    XG, YG = np.meshgrid(xg, xg)
    uh, vh = np.fft.fft2(np.sin(XG) * np.cos(YG)), np.fft.fft2(-np.cos(XG) * np.sin(YG))
    E0 = ns.energy(uh, vh)
    dt, steps = 0.05, 200
    for _ in range(steps):
        uh, vh = ns.step(uh, vh, dt)
    T = dt * steps
    ratio = ns.energy(uh, vh) / E0
    print(f"Taylor-Green, nu = {nu}, t = {T}: E/E0 = {ratio:.14f}, exact exp(-4 nu t) = {math.exp(-4 * nu * T):.14f}")
    check("Taylor-Green decays as exp(-4 nu t) to 1e-12", abs(ratio - math.exp(-4 * nu * T)) < 1e-12)

    # Dynamic similarity: same Re, different units -> identical dimensionless history.
    def run_case(L, U, Re, n=32, t_star=3.0, dt_star=0.01):
        nu = U * L / Re
        s = SpectralNS2D(n, L, nu)
        xs = np.arange(n) * L / n
        XS, YS = np.meshgrid(xs, xs)
        a, b = 2 * np.pi * XS / L, 2 * np.pi * YS / L
        # streamfunction psi = (U L / 2 pi) [sin a sin b + 0.5 cos(a + 2b)]
        uu = U * (np.sin(a) * np.cos(b) - np.sin(a + 2 * b))
        vv = -U * (np.cos(a) * np.sin(b) - 0.5 * np.sin(a + 2 * b))
        uh, vh = np.fft.fft2(uu), np.fft.fft2(vv)
        dt = dt_star * L / U
        hist, diss = [], []
        for i in range(int(round(t_star / dt_star))):
            if i == 100:
                dd = dt / 100
                up, vp = s.step(uh, vh, dd)
                um, vm = s.step(uh, vh, -dd)
                diss = ((s.energy(up, vp) - s.energy(um, vm)) / (2 * dd), -2 * nu * s.enstrophy(uh, vh))
            uh, vh = s.step(uh, vh, dt)
            hist.append(s.energy(uh, vh) / U ** 2)
        return np.array(hist), diss

    A, dA = run_case(2 * np.pi, 1.0, 200.0)
    B, _ = run_case(1.0, 3.0, 200.0)
    Cc, _ = run_case(2 * np.pi, 1.0, 50.0)
    print(f"dimensionless E/U^2 at t* = 3: case A (L = 2pi, U = 1, Re 200) {A[-1]:.12f}")
    print(f"                              case B (L = 1,  U = 3, Re 200) {B[-1]:.12f}")
    print(f"                              case C (L = 2pi, U = 1, Re 50) {Cc[-1]:.12f}")
    print(f"  max |A - B| over the run = {np.max(np.abs(A - B)):.1e}")
    print(f"  energy budget dE/dt = {dA[0]:.8f}, -2 nu Omega = {dA[1]:.8f}")
    check("same Re -> same dimensionless solution (to roundoff)", np.max(np.abs(A - B)) < 1e-12)
    check("different Re -> different solution", abs(A[-1] - Cc[-1]) > 1e-3)
    check("nonlinear term conserves energy: dE/dt = -2 nu * enstrophy", abs(dA[0] / dA[1] - 1) < 1e-6)


# ===========================================================================
# §10  Lid-driven cavity vs Ghia, Ghia & Shin (1982), Re = 100
# ===========================================================================

GHIA_Y = np.array([1.0, 0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5,
                   0.4531, 0.2813, 0.1719, 0.1016, 0.0703, 0.0625, 0.0547, 0.0])
GHIA_U = np.array([1.0, 0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641,
                   -0.20581, -0.21090, -0.15662, -0.10150, -0.06434, -0.04775, -0.04192,
                   -0.03717, 0.0])
GHIA_X = np.array([1.0, 0.9688, 0.9609, 0.9531, 0.9453, 0.9063, 0.8594, 0.8047, 0.5,
                   0.2344, 0.2266, 0.1563, 0.0938, 0.0781, 0.0703, 0.0625, 0.0])
GHIA_V = np.array([0.0, -0.05906, -0.07391, -0.08864, -0.10313, -0.16914, -0.22445, -0.24533,
                   0.05454, 0.17527, 0.17507, 0.16077, 0.12317, 0.10890, 0.10091, 0.09233, 0.0])
GHIA_PSI_MIN = -0.103423


def cavity_vorticity_streamfunction(N: int, Re: float, poisson: PoissonSolver, tol=1e-7):
    """Steady cavity by pseudo-time marching of the vorticity equation;
    psi from lap psi = -omega each step; Thom's wall vorticity."""
    h, nu = 1.0 / N, 1.0 / Re
    psi = np.zeros((N + 1, N + 1))
    w = np.zeros((N + 1, N + 1))                 # index [y, x]
    dt = min(0.2 * h * h / nu, 0.5 * h)
    for it in range(1, 400001):
        psi, _ = poisson.solve(-w, h)
        w[0, :] = -2 * psi[1, :] / h ** 2
        w[-1, :] = -2 * psi[-2, :] / h ** 2 - 2 / h            # lid u = 1
        w[:, 0] = -2 * psi[:, 1] / h ** 2
        w[:, -1] = -2 * psi[:, -2] / h ** 2
        u = (psi[2:, 1:-1] - psi[:-2, 1:-1]) / (2 * h)
        v = -(psi[1:-1, 2:] - psi[1:-1, :-2]) / (2 * h)
        wx = (w[1:-1, 2:] - w[1:-1, :-2]) / (2 * h)
        wy = (w[2:, 1:-1] - w[:-2, 1:-1]) / (2 * h)
        dw = -u * wx - v * wy + nu * laplacian(w, h)[1:-1, 1:-1]
        w[1:-1, 1:-1] += dt * dw
        if it % 500 == 0 and np.max(np.abs(dw)) < tol:
            break
    psi, _ = poisson.solve(-w, h)
    ic = N // 2
    ucl = np.zeros(N + 1)
    ucl[-1] = 1.0
    ucl[1:-1] = (psi[2:, ic] - psi[:-2, ic]) / (2 * h)
    vcl = np.zeros(N + 1)
    vcl[1:-1] = -(psi[ic, 2:] - psi[ic, :-2]) / (2 * h)
    return psi, ucl, vcl, it * dt


def ex10_cavity():
    # The course's cavity: where in time and Re is it?
    n, nu, steps = 49, 0.1, 80
    dx = 1 / (n - 1)
    dt = 0.15 * dx * dx / nu
    u = np.zeros((n, n)); v = np.zeros((n, n)); p = np.zeros((n, n))
    u[-1, :] = 1.0
    for _ in range(steps):
        u, v, p = course.lid_driven_step(u, v, p, dt, dx, nu, 1.0, pressure_iters=30)
    div = (u[1:-1, 2:] - u[1:-1, :-2] + v[2:, 1:-1] - v[:-2, 1:-1]) / (2 * dx)
    print(f"course Ch10 cavity: Re = U L / nu = {1 / nu:.0f}, t_end = {steps * dt:.4f} "
          f"(viscous time L^2/nu = {1 / nu:.0f}), max|div u| interior = {np.max(np.abs(div)):.2f}")
    _, ucl10, _, T10 = cavity_vorticity_streamfunction(32, 10.0, DSTDirect())
    print(f"  min u on the vertical centerline = {u[:, n // 2].min():.4f}; "
          f"steady Re = 10 (vorticity-streamfunction, N = 32, t = {T10:.1f}): {ucl10.min():.4f}")
    check("the course's cavity is an early transient (t << L^2/nu)", steps * dt < 0.01 / nu)
    check("... whose recirculation is far from the steady one", u[:, n // 2].min() > 0.5 * ucl10.min())

    # A steady Re = 100 solution to compare with Ghia et al. (1982).
    res = {}
    for N in (32, 64):
        t0 = perf_counter()
        psi, ucl, vcl, T = cavity_vorticity_streamfunction(N, 100.0, DSTDirect())
        el = perf_counter() - t0
        y = np.linspace(0, 1, N + 1)
        du = np.max(np.abs(np.interp(GHIA_Y, y, ucl) - GHIA_U))
        dv = np.max(np.abs(np.interp(GHIA_X, y, vcl) - GHIA_V))
        res[N] = (psi.min(), du, dv)
        print(f"Re = 100, N = {N}: psi_min = {psi.min():.6f} (Ghia {GHIA_PSI_MIN}), "
              f"max|u - Ghia| = {du:.4f}, max|v - Ghia| = {dv:.4f}, pseudo-time {T:.1f} "
              f"[{el:.1f} s, one run]")
        if N == 64:
            print("   y       u (Ghia)    u (N=64)")
            for yy, ug in zip(GHIA_Y[::2], GHIA_U[::2]):
                print(f"  {yy:.4f}  {ug:9.5f}  {np.interp(yy, y, ucl):9.5f}")
    rich = res[64][0] + (res[64][0] - res[32][0]) / 3
    print(f"Richardson-extrapolated psi_min (O(h^2)): {rich:.6f}")
    check("N = 64 centerline u within 0.005 of Ghia", res[64][1] < 0.005)
    check("N = 64 centerline v within 0.01 of Ghia", res[64][2] < 0.01)
    check("psi_min converges toward Ghia's value (|err| shrinks ~4x)",
          abs(res[64][0] - GHIA_PSI_MIN) * 2.5 < abs(res[32][0] - GHIA_PSI_MIN))


# ===========================================================================
# §11  Timestep budgets; diffusion = Schrodinger in imaginary time
# ===========================================================================

def ex11_budgets():
    print("explicit FTCS diffusion to t = 0.1 at nu = 0.05 on [0,1]^2 (dt = dx^2/(4 nu)):")
    print("     n     steps        cell-updates")
    prev = None
    ratios = []
    for n in (32, 64, 128, 256):
        dx = 1 / n
        dt = dx * dx / (4 * 0.05)
        steps = math.ceil(0.1 / dt)
        work = steps * n * n
        print(f"  {n:4d}  {steps:8d}  {work:16,d}" + (f"   (x{work / prev:.0f})" if prev else ""))
        if prev:
            ratios.append(work / prev)
        prev = work
    check("explicit diffusion work grows as n^4 in 2D (x16 per doubling)",
          all(abs(r - 16) < 0.5 for r in ratios))

    # Integrating factor: exact diffusion step regardless of dt.
    n, nu = 64, 0.05
    dx = 1 / n
    x = np.arange(n) * dx
    X, Y = np.meshgrid(x, x)
    q0 = np.sin(2 * np.pi * 3 * X) * np.cos(2 * np.pi * 2 * Y)
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    KX, KY = np.meshgrid(k, k)
    lam_fd = (4 / dx ** 2) * (np.sin(KX * dx / 2) ** 2 + np.sin(KY * dx / 2) ** 2)
    dt = 100 * dx * dx / (4 * nu)
    q = np.real(np.fft.ifft2(np.exp(-nu * lam_fd * dt) * np.fft.fft2(q0)))
    lam = (4 / dx ** 2) * (math.sin(2 * np.pi * 3 * dx / 2) ** 2 + math.sin(2 * np.pi * 2 * dx / 2) ** 2)
    err = float(np.max(np.abs(q - q0 * math.exp(-nu * lam * dt))))
    print(f"integrating-factor step at 100x the FTCS limit: error vs exact semi-discrete decay {err:.1e}")
    check("exponential (integrating-factor) diffusion has no stability limit", err < 1e-14)

    # Imaginary-time Schrodinger: psi_tau = (1/2) lap psi - V psi, 2D oscillator.
    n, Lb = 64, 16.0
    dx = Lb / n
    xs = -Lb / 2 + np.arange(n) * dx
    X, Y = np.meshgrid(xs, xs)
    V = 0.5 * (X ** 2 + Y ** 2)
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    KX, KY = np.meshgrid(k, k)
    K2 = KX ** 2 + KY ** 2

    def energy(psi):
        Tpsi = np.real(np.fft.ifft2(0.5 * K2 * np.fft.fft2(psi)))
        return float(np.sum(psi * (Tpsi + V * psi)) / np.sum(psi * psi))

    def relax(dtau, tau_end, record=False):
        psi = np.exp(-((X - 1.0) ** 2 + (Y - 0.5) ** 2) / 3.0)
        eV, eT = np.exp(-V * dtau / 2), np.exp(-K2 * dtau / 2)
        hist = []
        for i in range(int(round(tau_end / dtau))):
            psi = eV * np.real(np.fft.ifft2(eT * np.fft.fft2(eV * psi)))
            psi /= math.sqrt(float(np.sum(psi * psi)) * dx * dx)
            if record:
                hist.append(energy(psi))
        return psi, hist

    _, hist = relax(0.01, 14.0, record=True)
    E_inf = hist[-1]
    t1, t2 = 150, 350                                     # tau = 1.5 and 3.5
    slope = (math.log(hist[t2 - 1] - E_inf) - math.log(hist[t1 - 1] - E_inf)) / ((t2 - t1) * 0.01)
    psi2, _ = relax(0.02, 14.0)
    psi1, _ = relax(0.01, 14.0)
    e2, e1 = energy(psi2), energy(psi1)
    rich = e1 + (e1 - e2) / 15                            # energy error is O(dtau^4)
    print(f"imaginary-time split operator, 2D oscillator: E(dtau=0.02) - 1 = {e2 - 1:.2e}, "
          f"E(dtau=0.01) - 1 = {e1 - 1:.2e} (ratio {(e2 - 1) / (e1 - 1):.1f}; O(dtau^4) -> 16)")
    print(f"  Richardson (quartic) E0 = {rich:.12f} (exact 1)")
    print(f"  log-slope of E(tau) - E0 between tau = 1.5 and 3.5: {slope:.4f} "
          f"(theory -2 (E1 - E0) = -2)")
    check("ground-state energy 1.0 to 1e-9 after Richardson in dtau", abs(rich - 1.0) < 1e-9)
    check("excited admixture decays at rate 2 (E1 - E0)", abs(slope + 2.0) < 0.02)

    # Explicit Euler in imaginary time is stable iff dtau * lambda_max(H) <= 2;
    # lambda_max(-lap/2 on the grid) = 4/dx^2, so the bound is diffusive.
    lam_max = 4 / dx ** 2 + float(V.max())

    def ftcs_growth(dtau, steps=300):
        rng = np.random.default_rng(0)
        psi = rng.standard_normal((n, n))
        for _ in range(steps):
            lap = (np.roll(psi, 1, 0) + np.roll(psi, -1, 0) + np.roll(psi, 1, 1)
                   + np.roll(psi, -1, 1) - 4 * psi) / dx ** 2
            psi = psi + dtau * (0.5 * lap - V * psi)
        return float(np.max(np.abs(psi)))
    lim = 2 / lam_max
    g_ok, g_bad = ftcs_growth(0.95 * lim), ftcs_growth(1.1 * lim)
    print(f"explicit Euler in imaginary time, 2/lambda_max = 2/(4/dx^2 + max V) = {lim:.5f} "
          f"(kinetic part alone: dx^2/2 = {dx * dx / 2:.5f})")
    print(f"  max|psi| after 300 steps: at 0.95x {g_ok:.2e}, at 1.1x {g_bad:.2e}")
    check("explicit imaginary-time stepping hits the dtau <= 2/lambda_max(H) wall", g_ok < 10 and g_bad > 1e3)


# ===========================================================================
# §12  Profiling: find the hotspot, swap it, apply Amdahl
# ===========================================================================

def dst_pressure(p, rhs, dx, iters):
    """Drop-in replacement for course.jacobi_poisson: exact Dirichlet solve."""
    _ = iters, p
    return DSTDirect().solve(rhs, dx)[0]


def ex12_profiling():
    n, nu = 96, 0.08
    dx = 1 / (n - 1)
    dt = 0.12 * dx * dx / nu

    def fresh():
        u = np.zeros((n, n)); v = np.zeros((n, n)); p = np.zeros((n, n))
        u[-1, :] = 1.0
        return u, v, p

    def run(k=25):
        u, v, p = fresh()
        for _ in range(k):
            u, v, p = course.lid_driven_step(u, v, p, dt, dx, nu, 1.0, pressure_iters=25)
        return u, v

    pr = cProfile.Profile()
    pr.enable()
    run()
    pr.disable()
    st = pstats.Stats(pr, stream=io.StringIO())
    rows = sorted(((v[2], k[2]) for k, v in st.stats.items()), reverse=True)
    total = sum(r[0] for r in rows)
    top_t, top_name = rows[0]
    f = top_t / total
    print(f"cProfile self-time: top = {top_name} with {100 * f:.0f}% of the run")
    check("the pressure solve (jacobi_poisson) is the hotspot", top_name == "jacobi_poisson")

    t_base = best_ms(run, 3)
    saved = course.jacobi_poisson
    try:
        course.jacobi_poisson = dst_pressure            # swap the hotspot
        t_dst = best_ms(run, 3)
        u2, v2 = run()
    finally:
        course.jacobi_poisson = saved
    u1, v1 = run()
    d1 = np.max(np.abs((u1[1:-1, 2:] - u1[1:-1, :-2] + v1[2:, 1:-1] - v1[:-2, 1:-1]) / (2 * dx)))
    d2 = np.max(np.abs((u2[1:-1, 2:] - u2[1:-1, :-2] + v2[2:, 1:-1] - v2[:-2, 1:-1]) / (2 * dx)))
    print(f"(one run) 25 steps: Jacobi(25 its) {t_base:.1f} ms, DST exact {t_dst:.1f} ms; "
          f"Amdahl bound with an infinitely fast solver 1/(1-f) = {1 / (1 - f):.1f}x")
    inner = (slice(8, -8), slice(8, -8))
    di1 = np.max(np.abs(((u1[1:-1, 2:] - u1[1:-1, :-2] + v1[2:, 1:-1] - v1[:-2, 1:-1]) / (2 * dx))[inner]))
    di2 = np.max(np.abs(((u2[1:-1, 2:] - u2[1:-1, :-2] + v2[2:, 1:-1] - v2[:-2, 1:-1]) / (2 * dx))[inner]))
    print(f"max|div u| after 25 steps: Jacobi(25) {d1:.2f}, DST exact {d2:.2f}  "
          f"(away from walls: {di1:.2e} vs {di2:.2e})")
    check("an exact pressure solve does NOT fix the max divergence (walls: D_c G_c != 5-point Laplacian)",
          abs(d2 - d1) < 0.05 * d1)
    check("... while the interior divergence does drop (> 5x)", di2 * 5 < di1)


# ===========================================================================

def main() -> int:
    print("theory_examples.py — worked examples for THEORY.md (self-checking)")
    section("1. Discrete fluids: the modified equation of upwind")
    ex1_discrete()
    section("2. The cost of pure Python: boxing")
    ex2_interpreter()
    section("3. Vectorization: stencils are convolutions")
    ex3_vectorization()
    section("4. dtypes: promotion and precision floors")
    ex4_dtypes()
    section("5. Views, copies, in-place")
    ex5_views()
    section("6. Von Neumann analysis of the toolbox")
    ex6_von_neumann()
    section("7. Elliptic solvers: spectral radius and multigrid")
    ex7_elliptic()
    section("8. Spectral Poisson: accuracy and solvability")
    ex8_spectral()
    section("9. Projection and a spectral Navier-Stokes solver")
    ex9_projection()
    section("10. Lid-driven cavity vs Ghia et al. (1982)")
    ex10_cavity()
    section("11. Timestep budgets; imaginary-time Schrodinger")
    ex11_budgets()
    section("12. Profiling: hotspot, swap, Amdahl")
    ex12_profiling()
    print("\n=============================================")
    print(f" theory scorecard: {PASSED} / {TOTAL} checks passed")
    print("=============================================")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
