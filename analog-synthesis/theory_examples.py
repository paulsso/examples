#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — worked examples for THEORY.md (self-checking)
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this file. Each example
#  asserts its own results; the program exits nonzero if any example fails.
#
#  Reusable abstractions (each has several implementations behind one ABC):
#    Circuit           tiny complex-MNA AC solver; parses the R/L/C/V/E subset
#                      of circuits/*.cir                        (ch 1, 2, 5, 9, 10)
#    LinearStepper     one-step integrators for x' = Ax + Bu: forward/backward
#                      Euler, trapezoidal, semi-implicit (Chamberlin), RK4,
#                      exact exponential                        (ch 5, 8, 10)
#    Oscillator        ideal phase VCO (simulate.py) vs event-driven
#                      integrator + Schmitt relaxation core     (ch 4, 7)
#    ExpoConverter     ideal 2^CV (simulate.py) vs Ebers–Moll matched pair
#                      with temperature, tempco R, bulk resistance (ch 3, 4)
#    Transfer          memoryless gain cells: ideal VCA, OTA tanh, diode-
#                      linearized OTA, symmetric / asymmetric clippers (ch 6, 9)
#
#  Requires Python 3.10+ and NumPy only. Run: `make theory`.
# ============================================================================

from __future__ import annotations

import math
import re
import sys
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Callable

import numpy as np

import simulate as sim

HERE = Path(__file__).resolve().parent
CIRCUITS = HERE / "circuits"

K_B = 1.380649e-23        # J/K
Q_E = 1.602176634e-19     # C
T0 = 300.0                # K, design temperature used throughout
LN2 = math.log(2.0)


def vt(temp_k: float = T0) -> float:
    """Thermal voltage kT/q."""
    return K_B * temp_k / Q_E


def cents(f: float, f_ref: float) -> float:
    return 1200.0 * math.log2(f / f_ref)


def db(x: float) -> float:
    return 20.0 * math.log10(x)


# ---------------------------------------------------------------------------
# Example registry
# ---------------------------------------------------------------------------

EXAMPLES: list[tuple[str, str, Callable[[], None]]] = []


def example(tag: str, title: str):
    def deco(fn: Callable[[], None]) -> Callable[[], None]:
        EXAMPLES.append((tag, title, fn))
        return fn
    return deco


def expect(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def bisect(fn: Callable[[float], float], lo: float, hi: float, iters: int = 200) -> float:
    """Root of fn on [lo, hi] (sign change required), geometric bisection."""
    flo = fn(lo)
    expect(flo * fn(hi) < 0, f"bisect: no sign change on [{lo}, {hi}]")
    for _ in range(iters):
        mid = math.sqrt(lo * hi) if lo > 0 else 0.5 * (lo + hi)
        fm = fn(mid)
        if fm * flo > 0:
            lo, flo = mid, fm
        else:
            hi = mid
    return math.sqrt(lo * hi) if lo > 0 else 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Abstraction 1 — Circuit: complex modified-nodal analysis (AC small-signal)
# ---------------------------------------------------------------------------

_SUFFIX = {"t": 1e12, "g": 1e9, "meg": 1e6, "k": 1e3, "m": 1e-3,
           "u": 1e-6, "µ": 1e-6, "n": 1e-9, "p": 1e-12, "f": 1e-15}


def spice_value(tok: str) -> float:
    m = re.match(r"^([-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?)(meg|[tgkmuµnpf])?", tok.lower())
    if not m:
        raise ValueError(f"not a SPICE number: {tok!r}")
    return float(m.group(1)) * _SUFFIX.get(m.group(2) or "", 1.0)


Gain = float | Callable[[complex], complex]


class Circuit:
    """Linear AC circuit: R, L, C, independent V (AC phasor), VCVS E.

    Unknowns are node voltages (ground "0" eliminated) plus one branch
    current per voltage-defined element (V, E). Behavioral B sources are
    recorded in `skipped` — they are nonlinear and outside AC analysis.
    """

    def __init__(self) -> None:
        self.elems: list[tuple[str, str, tuple[str, ...], object]] = []
        self.skipped: list[str] = []

    # builders -------------------------------------------------------------
    def R(self, name, a, b, ohms):  self.elems.append(("R", name, (a, b), ohms)); return self
    def C(self, name, a, b, farads): self.elems.append(("C", name, (a, b), farads)); return self
    def L(self, name, a, b, henry):  self.elems.append(("L", name, (a, b), henry)); return self
    def V(self, name, a, b, ac=0.0): self.elems.append(("V", name, (a, b), ac)); return self

    def E(self, name, a, b, cp, cn, gain: Gain):
        self.elems.append(("E", name, (a, b, cp, cn), gain))
        return self

    def opamp(self, name, plus, minus, out, a0=2e5, gbw=3e6):
        """Single-pole op-amp: A(s) = A0 / (1 + s·A0/ωt), ωt = 2π·GBW."""
        wt = 2 * math.pi * gbw
        return self.E(name, out, "0", plus, minus, lambda s: a0 / (1 + s * a0 / wt))

    @classmethod
    def from_netlist(cls, text: str) -> "Circuit":
        c = cls()
        for raw in text.splitlines():
            line = raw.strip()
            if not line or line[0] in "*.+":
                continue
            tok = line.split()
            kind = tok[0][0].upper()
            if kind in "RLC":
                getattr(c, kind)(tok[0], tok[1], tok[2], spice_value(tok[3]))
            elif kind == "V":
                up = [t.upper() for t in tok]
                ac = spice_value(tok[up.index("AC") + 1]) if "AC" in up else 0.0
                c.V(tok[0], tok[1], tok[2], ac)
            elif kind == "E":
                c.E(tok[0], tok[1], tok[2], tok[3], tok[4], spice_value(tok[5]))
            else:
                c.skipped.append(tok[0])
        return c

    # analysis ---------------------------------------------------------------
    def nodes(self) -> list[str]:
        seen: list[str] = []
        for _, _, nodes, _ in self.elems:
            for n in nodes:
                if n != "0" and n not in seen:
                    seen.append(n)
        return seen

    def system(self, f: float, drive: dict[str, complex] | None = None):
        drive = drive or {}
        nodes = self.nodes()
        idx = {n: i for i, n in enumerate(nodes)}
        branches = [e for e in self.elems if e[0] in "VE"]
        size = len(nodes) + len(branches)
        Y = np.zeros((size, size), dtype=complex)
        rhs = np.zeros(size, dtype=complex)
        s = 2j * math.pi * f

        def at(n):
            return idx.get(n)

        def admit(a, b, y):
            ia, ib = at(a), at(b)
            if ia is not None: Y[ia, ia] += y
            if ib is not None: Y[ib, ib] += y
            if ia is not None and ib is not None:
                Y[ia, ib] -= y
                Y[ib, ia] -= y

        k = len(nodes)
        for kind, name, nd, val in self.elems:
            if kind == "R":
                admit(nd[0], nd[1], 1.0 / val)
            elif kind == "C":
                admit(nd[0], nd[1], s * val)
            elif kind == "L":
                if f == 0:
                    raise ValueError("inductor at DC: use a small f > 0")
                admit(nd[0], nd[1], 1.0 / (s * val))
            else:  # V or E: branch current k
                ia, ib = at(nd[0]), at(nd[1])
                if ia is not None: Y[ia, k] += 1; Y[k, ia] += 1
                if ib is not None: Y[ib, k] -= 1; Y[k, ib] -= 1
                if kind == "V":
                    rhs[k] = drive.get(name, val)
                else:
                    g = val(s) if callable(val) else val
                    ic, idn = at(nd[2]), at(nd[3])
                    if ic is not None: Y[k, ic] -= g
                    if idn is not None: Y[k, idn] += g
                k += 1
        return Y, rhs, idx

    def solve(self, f: float, drive=None) -> dict[str, complex]:
        Y, rhs, idx = self.system(f, drive)
        x = np.linalg.solve(Y, rhs)
        out = {n: x[i] for n, i in idx.items()}
        out["0"] = 0j
        return out

    def h(self, out: str, f: float, ref: str | None = None, drive=None) -> complex:
        v = self.solve(f, drive)
        return v[out] / v[ref] if ref else v[out]


def f_minus3db(hfun: Callable[[float], complex], f_lo: float, f_hi: float, ref: float | None = None) -> float:
    g0 = abs(hfun(f_lo)) if ref is None else ref
    return bisect(lambda f: abs(hfun(f)) - g0 / math.sqrt(2), f_lo, f_hi)


# ---------------------------------------------------------------------------
# Abstraction 2 — LinearStepper: one-step methods for x' = A x + B u
# ---------------------------------------------------------------------------

class LinearStepper(ABC):
    """Discretize x' = Ax + Bu into x[n+1] = M x[n] + N u[n] (u held over the step)."""
    name = "?"

    @abstractmethod
    def discretize(self, A: np.ndarray, B: np.ndarray, h: float) -> tuple[np.ndarray, np.ndarray]:
        ...

    def run(self, A, B, h, u: np.ndarray, x0=None) -> np.ndarray:
        M, N = self.discretize(A, B, h)
        x = np.zeros(A.shape[0]) if x0 is None else np.asarray(x0, float)
        out = np.empty((len(u), A.shape[0]))
        Nv = N[:, 0]
        for i, ui in enumerate(u):
            x = M @ x + Nv * ui
            out[i] = x
        return out


class ForwardEuler(LinearStepper):
    name = "forward Euler"

    def discretize(self, A, B, h):
        return np.eye(len(A)) + h * A, h * B


class BackwardEuler(LinearStepper):
    name = "backward Euler"

    def discretize(self, A, B, h):
        P = np.linalg.inv(np.eye(len(A)) - h * A)
        return P, P @ (h * B)


class Trapezoidal(LinearStepper):
    name = "trapezoidal"

    def discretize(self, A, B, h):
        I = np.eye(len(A))
        P = np.linalg.inv(I - 0.5 * h * A)
        return P @ (I + 0.5 * h * A), P @ (h * B)


class SemiImplicitEuler(LinearStepper):
    """Gauss–Seidel split: (I − hL) x⁺ = (I + h(D+U)) x + hBu.

    For the two-integrator loop with state (bp, lp) this is exactly the
    Chamberlin SVF update in simulate.svf_process (symplectic Euler).
    """
    name = "semi-implicit (Chamberlin)"

    def discretize(self, A, B, h):
        Lo = np.tril(A, -1)
        P = np.linalg.inv(np.eye(len(A)) - h * Lo)
        return P @ (np.eye(len(A)) + h * (A - Lo)), P @ (h * B)


class RK4(LinearStepper):
    name = "RK4"

    def discretize(self, A, B, h):
        I = np.eye(len(A))
        hA = h * A
        M = I + hA + hA @ hA / 2 + hA @ hA @ hA / 6 + hA @ hA @ hA @ hA / 24
        N = (h * I + h * hA / 2 + h * hA @ hA / 6 + h * hA @ hA @ hA / 24) @ B
        return M, N


class ExactExponential(LinearStepper):
    """M = exp(hA) by scaling-and-squaring Taylor; N = A⁻¹(M − I)B (ZOH)."""
    name = "exact exp(hA)"

    def discretize(self, A, B, h):
        hA = h * A
        sq = max(0, int(math.ceil(math.log2(max(np.abs(hA).sum(), 1e-300)))) + 1)
        X = hA / 2**sq
        M, term = np.eye(len(A)), np.eye(len(A))
        for k in range(1, 25):
            term = term @ X / k
            M = M + term
        for _ in range(sq):
            M = M @ M
        return M, np.linalg.solve(A, (M - np.eye(len(A))) @ B)


STEPPERS: list[LinearStepper] = [ForwardEuler(), BackwardEuler(), Trapezoidal(),
                                 SemiImplicitEuler(), RK4(), ExactExponential()]


def svf_state_space(fc: float, q: float, sr: float):
    """Continuous two-integrator loop in the units of simulate.svf_process.

    State (bp, lp); h = 1 sample, ω·h = f = 2 sin(π fc / sr).
    """
    f = 2.0 * math.sin(math.pi * min(fc, sr * 0.25) / sr)
    qi = 1.0 / max(q, 0.5)
    A = f * np.array([[-qi, -1.0], [1.0, 0.0]])
    B = f * np.array([[1.0], [0.0]])
    return A, B, f


def svf_response(fc: float, q: float, sr: float, freqs, tap: int = 1) -> np.ndarray:
    """Exact frequency response of simulate.svf_process (tap 0 = BP, 1 = LP).

    Outputs are the *updated* states, y[n] = x[n+1], so H(z) = z (zI − M)⁻¹ N.
    """
    A, B, _ = svf_state_space(fc, q, sr)
    M, N = SemiImplicitEuler().discretize(A, B, 1.0)
    out = []
    for fr in np.atleast_1d(freqs):
        z = np.exp(2j * math.pi * fr / sr)
        out.append((z * np.linalg.solve(z * np.eye(2) - M, N))[tap, 0])
    return np.array(out)


# ---------------------------------------------------------------------------
# Abstraction 3 — Oscillator
# ---------------------------------------------------------------------------

class Oscillator(ABC):
    @abstractmethod
    def nominal_hz(self) -> float: ...

    @abstractmethod
    def render(self, duration: float, sr: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]: ...


class PhaseVCO(Oscillator):
    """The scorecard's ideal oscillator (simulate.simulate_triangle_vco)."""

    def __init__(self, f_hz: float, amp: float = 5.0):
        self.f, self.amp = f_hz, amp

    def nominal_hz(self):
        return self.f

    def render(self, duration, sr):
        return sim.simulate_triangle_vco(self.f, duration, sr, self.amp)


class RelaxationVCO(Oscillator):
    """Integrator + Schmitt core, simulated event by event (exact piecewise-linear).

    The ramp rises at s_up while the Schmitt output is high and falls at
    s_down while low. The comparator flips `delay` seconds *after* the ramp
    crosses ±vth, so the ramp overshoots by s·delay at each turn.
    """

    def __init__(self, s_up: float, s_down: float, vth: float, delay: float = 0.0, sq_amp: float = 5.0):
        self.su, self.sd, self.vth, self.delay, self.sq_amp = s_up, s_down, vth, delay, sq_amp

    @classmethod
    def from_opamp(cls, R, C, R1, Rf, vsat, delay=0.0):
        """Voltage-mode core: integrator fed ±vsat via R; Schmitt Vth = vsat·R1/Rf."""
        s = vsat / (R * C)
        return cls(s, s, vsat * R1 / Rf, delay, vsat)

    @classmethod
    def from_current(cls, i_charge, C, vth, delay=0.0, leak=0.0):
        """Current-mode core (expo current into C). `leak` adds to one ramp, subtracts from the other."""
        return cls((i_charge - leak) / C, (i_charge + leak) / C, vth, delay)

    def breakpoints(self, duration: float):
        t, v = 0.0, -(self.vth + self.sd * self.delay)   # start on the steady-state trough
        ts, vs = [t], [v]
        rising = True
        while t <= duration:
            if rising:
                t += (self.vth - v) / self.su + self.delay
                v = self.vth + self.su * self.delay
            else:
                t += (v + self.vth) / self.sd + self.delay
                v = -(self.vth + self.sd * self.delay)
            ts.append(t)
            vs.append(v)
            rising = not rising
        return np.array(ts), np.array(vs)

    def period(self) -> float:
        tb, _ = self.breakpoints(20.0 * self.nominal_hz() ** -1)
        return float(np.mean(np.diff(tb[::2])))

    def nominal_hz(self):
        """Closed form: T = (2Vth + s_d τ)/s_u + (2Vth + s_u τ)/s_d + 2τ."""
        tau = self.delay
        T = (2 * self.vth + self.sd * tau) / self.su + (2 * self.vth + self.su * tau) / self.sd + 2 * tau
        return 1.0 / T

    def render(self, duration, sr):
        n = int(duration * sr)
        t = np.arange(n) / sr
        tb, vb = self.breakpoints(duration)
        tri = np.interp(t, tb, vb)
        seg = np.searchsorted(tb, t, side="right") - 1
        sq = np.where(seg % 2 == 0, self.sq_amp, -self.sq_amp)
        return t, tri, sq


# ---------------------------------------------------------------------------
# Abstraction 4 — ExpoConverter
# ---------------------------------------------------------------------------

class ExpoConverter(ABC):
    i_ref: float

    @abstractmethod
    def current(self, cv: float, temp_k: float = T0) -> float: ...

    def error_cents(self, cv: float, temp_k: float = T0) -> float:
        return cents(self.current(cv, temp_k), self.i_ref * 2.0 ** cv)


class IdealExpo(ExpoConverter):
    def __init__(self, i_ref: float = 10e-6):
        self.i_ref = i_ref

    def current(self, cv, temp_k=T0):
        return sim.expo_current(cv, self.i_ref)


class BJTPairExpo(ExpoConverter):
    """Matched NPN pair, Ebers–Moll forward-active: Ic = Is·exp(Vbe/VT).

    Base drive ΔV = k(T)·CV with k(T0) = VT(T0)·ln2 per volt (18 mV/V).
    k(T) follows a divider Ra : Rt(T), Rt = Rt0·(1 + α(T − T0)):
        alpha=None        → fixed resistors (no compensation)
        ra_over_rt=inf    → k ∝ Rt (ideal tempco leg)
    r_bulk: emitter+base bulk resistance (Ω) of each transistor.
    is_ratio: Is2/Is1 (pair mismatch).
    Solves VT·(x − ln m) + r·Iref·(eˣ − 1) = k·CV for x = ln(Iout/Iref).
    """

    def __init__(self, i_ref=10e-6, alpha=None, ra_over_rt=math.inf, r_bulk=0.0, is_ratio=1.0):
        self.i_ref, self.alpha, self.ratio = i_ref, alpha, ra_over_rt
        self.r_bulk, self.m = r_bulk, is_ratio

    def k(self, temp_k):
        k0 = vt(T0) * LN2
        if self.alpha is None:
            return k0
        rt = 1.0 + self.alpha * (temp_k - T0)
        if math.isinf(self.ratio):
            return k0 * rt
        return k0 * rt / (self.ratio + rt) * (self.ratio + 1.0)

    def current(self, cv, temp_k=T0):
        v_t, dv, lnm = vt(temp_k), self.k(temp_k) * cv, math.log(self.m)
        x = dv / v_t + lnm
        for _ in range(60):  # Newton; g is convex and increasing → monotone convergence
            g = v_t * (x - lnm) + self.r_bulk * self.i_ref * (math.exp(x) - 1.0) - dv
            gp = v_t + self.r_bulk * self.i_ref * math.exp(x)
            step = g / gp
            x -= step
            if abs(step) < 1e-15:
                break
        return self.i_ref * math.exp(x)


# ---------------------------------------------------------------------------
# Abstraction 5 — Transfer: memoryless gain cells and clippers
# ---------------------------------------------------------------------------

class Transfer(ABC):
    @abstractmethod
    def __call__(self, v: np.ndarray) -> np.ndarray: ...


class IdealVCA(Transfer):
    def __init__(self, cv: float):
        self.g = sim.ota_vca_gain(cv)

    def __call__(self, v):
        return self.g * v


class OTA(Transfer):
    """Bipolar OTA: Iout = Iabc·tanh(Vd / 2VT), into r_load → volts."""

    def __init__(self, i_abc=1e-3, r_load=1.0, temp_k=T0):
        self.i_abc, self.r, self.vt = i_abc, r_load, vt(temp_k)

    def gm(self):
        return self.i_abc / (2 * self.vt)

    def __call__(self, v):
        return self.r * self.i_abc * np.tanh(v / (2 * self.vt))


class LinearizedOTA(Transfer):
    """LM13700-style: input current i = v/r_in into a diode pair biased by I_D.

    Vd = 2VT_d·artanh(2i/I_D); Iout = Iabc·tanh(Vd/2VT_ota) = (2Iabc/I_D)·i exactly
    when the diodes and the OTA pair share VT. vt_ratio = VT_d/VT_ota ≠ 1 breaks it.
    """

    def __init__(self, i_abc=1e-3, i_d=1e-3, r_in=10e3, r_load=1.0, vt_ratio=1.0):
        self.i_abc, self.i_d, self.r_in, self.r, self.ratio = i_abc, i_d, r_in, r_load, vt_ratio

    def __call__(self, v):
        x = np.clip(2 * (v / self.r_in) / self.i_d, -0.999999, 0.999999)
        return self.r * self.i_abc * np.tanh(self.ratio * np.arctanh(x))


class SymmetricClip(Transfer):
    def __init__(self, drive=3.0):
        self.g = drive

    def __call__(self, v):
        return np.tanh(self.g * v)


class AsymmetricClip(Transfer):
    """tanh with a bias point: an odd function shifted off-centre (single-ended stage)."""

    def __init__(self, drive=3.0, bias=0.4):
        self.g, self.b = drive, bias

    def __call__(self, v):
        return np.tanh(self.g * v + self.b) - math.tanh(self.b)


def harmonics(tf: Transfer, amp: float, n_harm: int = 7, n: int = 4096, cycles: int = 16) -> np.ndarray:
    """Amplitudes of harmonics 1..n_harm of tf(amp·sin) (exact bins, rectangular window)."""
    x = amp * np.sin(2 * math.pi * cycles * np.arange(n) / n)
    spec = np.abs(np.fft.rfft(tf(x))) * 2 / n
    return np.array([spec[cycles * k] for k in range(1, n_harm + 1)])


def johnson_vrms(r_ohm: float, bw: float, temp_k: float = T0) -> float:
    return math.sqrt(4 * K_B * temp_k * r_ohm * bw)


def shot_irms(i_dc: float, bw: float) -> float:
    return math.sqrt(2 * Q_E * i_dc * bw)


# ===========================================================================
# Chapter 1 — conventions, buffer, finite GBW
# ===========================================================================

@example("1.1", "Eurorack levels in dBu/dBV and rail headroom")
def ex_1_1():
    vpk = 5.0
    vrms = vpk / math.sqrt(2)
    dbu = db(vrms / 0.7746)
    dbv = db(vrms)
    plus4 = 0.7746 * 10 ** (4 / 20)
    swing = 10.5  # assumed TL07x output swing on ±12 V into 10 kΩ
    print(f"  10 Vpp sine: {vrms:.3f} V rms = {dbu:+.2f} dBu = {dbv:+.2f} dBV")
    print(f"  pro line +4 dBu = {plus4:.3f} V rms → Eurorack is {dbu - 4:.2f} dB hotter")
    print(f"  consumer −10 dBV = {10**(-10/20):.3f} V rms → Eurorack is {dbv + 10:.2f} dB hotter")
    print(f"  headroom to ±{swing} V swing: {db(swing / vpk):.2f} dB (clip at {db(swing / math.sqrt(2) / 0.7746):+.2f} dBu)")
    expect(abs(dbu - 13.19) < 0.01, "10 Vpp ≈ +13.2 dBu")
    expect(abs(db(swing / vpk) - 6.44) < 0.01, "headroom ≈ 6.4 dB")


@example("1.2", "ch01-buffer.cir through the MNA solver")
def ex_1_2():
    c = Circuit.from_netlist((CIRCUITS / "ch01-buffer.cir").read_text())
    g = c.h("vout", 1000.0, ref="vin")
    a_eff = 1e6 * 100e3 / (100e3 + 10)
    print(f"  elements: {[e[1] for e in c.elems]}  skipped: {c.skipped}")
    print(f"  |Vout/Vin| = 1 − {1 - abs(g):.3e}  ({db(abs(g)):.2e} dB), phase {math.degrees(np.angle(g)):.1e}°")
    expect(abs(abs(g) - a_eff / (1 + a_eff)) < 1e-12, "closed-loop gain A/(1+A)")


@example("1.3", "finite-GBW op-amp: buffer and ×10 bandwidth")
def ex_1_3():
    a0, gbw = 2e5, 3e6
    buf = Circuit().V("VIN", "in", "0", 1).opamp("U1", "in", "out", "out", a0, gbw).R("RL", "out", "0", 10e3)
    x10 = (Circuit().V("VIN", "in", "0", 1).opamp("U1", "in", "fb", "out", a0, gbw)
           .R("RF", "out", "fb", 90e3).R("RG", "fb", "0", 10e3))
    f_buf = f_minus3db(lambda f: buf.h("out", f), 10.0, 1e8)
    f_x10 = f_minus3db(lambda f: x10.h("out", f), 10.0, 1e8)
    g20 = buf.h("out", 20e3)
    print(f"  buffer:  f−3dB = {f_buf/1e6:.4f} MHz (β·GBW = {gbw/1e6:.1f} MHz)")
    print(f"  ×10 amp: f−3dB = {f_x10/1e3:.2f} kHz (β·GBW = {gbw/10/1e3:.0f} kHz)")
    print(f"  buffer @ 20 kHz: {db(abs(g20)):.2e} dB, phase {math.degrees(np.angle(g20)):.3f}°")
    expect(abs(f_buf / gbw - 1) < 1e-3, "buffer BW ≈ GBW")
    expect(abs(f_x10 / (gbw / 10) - 1) < 2e-3, "×10 BW ≈ GBW/10")
    expect(abs(math.degrees(np.angle(g20)) + math.degrees(math.atan(20e3 / gbw))) < 1e-3, "phase = −atan(f/GBW)")


# ===========================================================================
# Chapter 2 — summer, integrator, Schmitt, rectifier
# ===========================================================================

@example("2.1", "inverting summer: noise gain with finite A0")
def ex_2_1():
    a0 = 2e5
    for n_in in (2, 8):
        c = Circuit().opamp("U1", "0", "sum", "out", a0, 3e6).R("RF", "out", "sum", 10e3)
        for i in range(n_in):
            c.V(f"V{i}", f"in{i}", "0", 1.0 if i < 2 else 0.0).R(f"R{i}", f"in{i}", "sum", 10e3)
        v = c.h("out", 1.0).real
        ng = 1 + n_in
        print(f"  {n_in} inputs: Vout = {v:.7f} V (ideal −2), noise gain {ng}, error {(-2 - v) / 2 * 1e6:+.1f} ppm "
              f"(predicted {-ng / a0 * 1e6:+.1f})")
        expect(abs(v - (-2 / (1 + ng / a0))) < 1e-6, "Vout = −ΣV / (1 + NG/A0)")


@example("2.2", "integrator: leaky pole at 1/(A0·RC), excess phase near GBW")
def ex_2_2():
    a0, gbw, R, C = 2e5, 3e6, 10e3, 10e-9
    c = Circuit().V("VIN", "in", "0", 1).R("R", "in", "n", R).C("C", "n", "out", C).opamp("U1", "0", "n", "out", a0, gbw)
    print("  f (Hz)      |H|/|ideal| (dB)   phase err (°)")
    rows = {}
    for f in (0.001, 0.008, 1.0, 1591.55, 20e3, 300e3):
        hreal = c.h("out", f)
        hid = -1 / (2j * math.pi * f * R * C)
        dmag = db(abs(hreal) / abs(hid))
        dph = math.degrees(np.angle(hreal / hid))
        rows[f] = (dmag, dph)
        print(f"  {f:<10g}  {dmag:+14.4f}     {dph:+10.4f}")
    f_leak = 1 / (2 * math.pi * a0 * R * C)
    print(f"  leak corner 1/(2π·A0·RC) = {f_leak*1e3:.2f} mHz; unity-gain f = 1/(2πRC) = {1/(2*math.pi*R*C):.2f} Hz")
    expect(abs(rows[0.008][0] + 3.0) < 0.1, "−3 dB at the leak corner")
    expect(abs(rows[1591.55][1]) < 0.05, "phase error tiny in the audio band")
    expect(abs(rows[300e3][1] + math.degrees(math.atan(300e3 / gbw))) < 0.1, "excess phase ≈ −atan(f/GBW)")


@example("2.3", "Schmitt hysteresis vs comparator chatter on a noisy ramp")
def ex_2_3():
    rng = np.random.default_rng(1)
    sr, dur = 10_000, 1.0
    t = np.arange(int(sr * dur)) / sr
    v = -1 + 2 * t + rng.normal(0, 0.01, t.size)      # slow ramp + 10 mV rms noise

    def transitions(vh, vl):
        state, n = -1, 0
        for x in v:
            if state < 0 and x > vh:
                state, n = 1, n + 1
            elif state > 0 and x < vl:
                state, n = -1, n + 1
        return n

    bare = transitions(0.0, 0.0)
    vsat, r1, rf = 10.0, 1e3, 100e3          # ±Vsat·R1/Rf = ±100 mV
    hyst = transitions(vsat * r1 / rf, -vsat * r1 / rf)
    print(f"  plain comparator: {bare} output transitions; Schmitt ±{vsat*r1/rf*1e3:.0f} mV: {hyst}")
    expect(bare > 5 and hyst == 1, "hysteresis removes chatter")


@example("2.4", "precision rectifier: dead zone and slew recovery")
def ex_2_4():
    a0, vd, slew = 2e5, 0.6, 13e6           # TL07x slew 13 V/µs
    dead = vd / a0
    t_rec = 2 * vd / slew
    frac = t_rec * 20e3 * 2                  # two zero crossings per cycle
    print(f"  dead zone Vd/A0 = {dead*1e6:.1f} µV (plain diode: {vd*1e3:.0f} mV)")
    print(f"  slew recovery 2Vd/SR = {t_rec*1e9:.0f} ns → {frac*100:.2f}% of a 20 kHz period is glitch")
    expect(dead < 5e-6 and frac < 0.01, "superdiode is precise in the audio band")


# ===========================================================================
# Chapter 3 — exponential converter
# ===========================================================================

@example("3.1", "matched pair: Is cancels; Is mismatch is a pure pitch offset")
def ex_3_1():
    ideal = BJTPairExpo()
    mism = BJTPairExpo(is_ratio=1.05)
    offs = [mism.error_cents(cv) for cv in range(6)]
    print(f"  ideal pair error @ CV 0..5: {[round(ideal.error_cents(cv), 9) for cv in range(6)]} cents")
    print(f"  Is2/Is1 = 1.05 → offset {offs[0]:.2f} cents at every CV (1200·log2 1.05 = {1200*math.log2(1.05):.2f})")
    expect(max(abs(ideal.error_cents(cv)) for cv in range(6)) < 1e-9, "ideal pair tracks")
    expect(max(offs) - min(offs) < 1e-9, "mismatch is CV-independent")
    expect(abs(sim.expo_current(1.0) / sim.expo_current(0.0) - 2) < 1e-12, "simulate.expo_current doubles per volt")


@example("3.2", "temperature: VT = kT/q and tempco compensation")
def ex_3_2():
    dT, cv = 10.0, 5.0
    ratio = 27.0
    a_opt = (1 + ratio) / (ratio * T0)
    cases = [("fixed resistors", BJTPairExpo()),
             ("ideal 1/T0 leg (Rt ≪ Ra)", BJTPairExpo(alpha=1 / T0)),
             ("3300 ppm/K, Ra/Rt = 27", BJTPairExpo(alpha=3300e-6, ra_over_rt=ratio)),
             ("3500 ppm/K, Ra/Rt = 27", BJTPairExpo(alpha=3500e-6, ra_over_rt=ratio)),
             (f"{a_opt*1e6:.0f} ppm/K, Ra/Rt = 27", BJTPairExpo(alpha=a_opt, ra_over_rt=ratio))]
    print(f"  VT(300 K) = {vt()*1e3:.3f} mV; VT·ln2 = {vt()*LN2*1e3:.3f} mV/oct; dVT/VT/dT = {1e6/T0:.0f} ppm/K")
    print(f"  error at CV = {cv:.0f} V (5 octaves up), ΔT = +{dT:.0f} K:")
    res = {}
    for name, e in cases:
        res[name] = e.error_cents(cv, T0 + dT)
        print(f"    {name:<28s} {res[name]:+9.3f} cents")
    expect(abs(res["fixed resistors"] - 1200 * cv * (T0 / (T0 + dT) - 1)) < 1e-6, "uncompensated = 1200·n·(T0/T − 1)")
    expect(abs(res["ideal 1/T0 leg (Rt ≪ Ra)"]) < 1e-9, "linear tempco = linear VT ⇒ exact")
    expect(abs(list(res.values())[-1]) < 0.5, "α = (1+Ra/Rt)/(Ra/Rt·T0) cancels to first order")


@example("3.3", "bulk resistance flattens the top octaves")
def ex_3_3():
    e = BJTPairExpo(i_ref=1e-6, r_bulk=1.0)
    print("  CV   Iout        error (Newton)   first-order −1200·r(I−Iref)/(VT ln2)")
    for cv in (5, 8, 10):
        i_id = 1e-6 * 2 ** cv
        err = e.error_cents(cv)
        fo = -1200 * 1.0 * (i_id - 1e-6) / (vt() * LN2)
        print(f"  {cv:<3d}  {e.current(cv)*1e6:8.2f} µA  {err:+10.2f} cents   {fo:+10.2f} cents")
        if cv <= 8:
            expect(abs(err / fo - 1) < 0.15, "first-order estimate within 15%")
    expect(e.error_cents(10) < -50, "1 Ω costs > 50 cents at 1 mA")


# ===========================================================================
# Chapter 4 — relaxation VCO
# ===========================================================================

@example("4.1", "relaxation period T = 4RC·R1/Rf, independent of Vsat")
def ex_4_1():
    R, C, R1, Rf = 100e3, 10e-9, 10e3, 20e3
    T_pred = 4 * R * C * R1 / Rf
    for vsat in (10.0, 11.0):
        osc = RelaxationVCO.from_opamp(R, C, R1, Rf, vsat)
        t, tri, _ = osc.render(0.1, 1e6)
        f_meas = sim.measure_freq(t, tri)
        print(f"  Vsat = {vsat:4.1f} V: event period {osc.period()*1e3:.6f} ms, "
              f"sampled f = {f_meas:.3f} Hz (predicted {1/T_pred:.3f})")
        expect(abs(f_meas * T_pred - 1) < 5e-4, "measured f = Rf/(4RC·R1)")


@example("4.2", "comparator delay → HF tracking error; current feedforward trims it")
def ex_4_2():
    C, vth, f0 = 10e-9, 5.0, 27.5
    tau = 20.0 / 13e6                     # ±10 V swing at 13 V/µs
    expo = IdealExpo(i_ref=4 * C * vth * f0)
    kappa = tau / (LN2 * C * vth)         # ΔCV per ampere of expo current
    print(f"  τd = {tau*1e6:.2f} µs, I(CV=0) = {expo.i_ref*1e6:.2f} µA, κ = {kappa:.1f} V/A")
    print("  CV  target Hz   error (cents)   with feedforward ΔCV = κ·I")
    errs = {}
    for cv in (0, 3, 6, 9):
        ft = f0 * 2 ** cv
        f_raw = 1 / RelaxationVCO.from_current(expo.current(cv), C, vth, tau).period()
        i = expo.current(cv)
        for _ in range(100):              # I = I0·2^(CV + κI), a contraction here
            i = expo.i_ref * 2 ** (cv + kappa * i)
        f_cmp = 1 / RelaxationVCO.from_current(i, C, vth, tau).period()
        e_raw, e_cmp = cents(f_raw, ft), cents(f_cmp, ft)
        errs[cv] = (e_raw, e_cmp)
        print(f"  {cv}   {ft:9.1f}   {e_raw:+10.2f}      {e_cmp:+8.3f}")
        expect(abs(e_raw - (-1200 * math.log2(1 + 4 * tau * ft))) < 1e-6, "error = −1200·log2(1 + 4τf)")
    expect(max(abs(errs[cv][1]) for cv in (0, 3, 6)) < 0.5, "feedforward: < 0.5 cent through 1.76 kHz")
    expect(abs(errs[9][0] / errs[9][1]) > 15, "residual at 14 kHz is second order (> 15× smaller)")


@example("4.3", "triangle and square spectra of the sampled scorecard VCO")
def ex_4_3():
    sr, f, N = 128_000, 1000.0, 8192
    _, tri, sq = PhaseVCO(f).render(N / sr, sr)
    P = int(sr / f)
    for name, x, power in (("triangle", tri, 2), ("square", sq, 1)):
        spec = np.abs(np.fft.rfft(x))
        k1 = N // P
        r3, r5 = spec[3 * k1] / spec[k1], spec[5 * k1] / spec[k1]
        alias3 = (math.sin(math.pi / P) / math.sin(3 * math.pi / P)) ** power
        print(f"  {name:8s}: h3/h1 = {r3:.5f} (continuous 1/{3**power} = {1/3**power:.5f}, "
              f"sampled-periodic {alias3:.5f}); h5/h1 = {r5:.5f}")
        expect(abs(r3 - alias3) < 1e-9, "DFT of a sampled periodic wave = folded (aliased) series")
        expect(abs(r3 * 3 ** power - 1) < 0.01, "close to the continuous 1/n^p law")


# ===========================================================================
# Chapter 5 — SVF, oscillator, kT/C
# ===========================================================================

@example("5.1", "simulate.svf_process is semi-implicit Euler on the 2-integrator loop")
def ex_5_1():
    rng = np.random.default_rng(5)
    x = rng.normal(size=4000)
    sr = 48_000
    for q in (0.707, 8.0):
        lp, bp, _ = sim.svf_process(x, sr, 1000.0, q)
        A, B, _ = svf_state_space(1000.0, q, sr)
        st = SemiImplicitEuler().run(A, B, 1.0, x)
        d = max(np.max(np.abs(st[:, 0] - bp)), np.max(np.abs(st[:, 1] - lp)))
        print(f"  Q = {q:5.3f}: max |stepper − svf_process| = {d:.2e}")
        expect(d < 1e-9, "identical recurrences")


@example("5.2", "undamped loop under six integrators: |λ| and tuning at 1 kHz / 48 kHz")
def ex_5_2():
    sr, fc = 48_000, 1000.0
    A, B, f = svf_state_space(fc, 1e12, sr)
    A[0, 0] = 0.0                                   # remove damping: pure harmonic oscillator
    print(f"  f = 2·sin(π·fc/sr) = {f:.6f}")
    print("  method                      |λ|          freq (Hz)    energy change over 1 s")
    out = {}
    for st in STEPPERS:
        M, _ = st.discretize(A, B, 1.0)
        lam = np.linalg.eigvals(M)
        rho = float(np.max(np.abs(lam)))
        fr = abs(np.angle(lam[0])) * sr / (2 * math.pi)
        out[st.name] = (rho, fr)
        print(f"  {st.name:26s}  {rho:.9f}  {fr:10.4f}   {20*sr*math.log10(rho):+10.3f} dB")
    rho, fr = out["semi-implicit (Chamberlin)"]
    expect(abs(rho - 1) < 1e-12 and abs(fr - fc) < 1e-6, "det M = 1 and θ = 2·asin(f/2) = 2π fc/sr exactly")
    expect(out["forward Euler"][0] > 1 > out["backward Euler"][0], "FE grows, BE decays")
    expect(abs(out["trapezoidal"][0] - 1) < 1e-12, "trapezoid is energy-neutral (but warps tuning)")
    f_tr = 2 * math.atan(f / 2) * sr / (2 * math.pi)
    expect(abs(out["trapezoidal"][1] - f_tr) < 1e-6, "trapezoid frequency = 2·atan(ωh/2)")


@example("5.3", "Chamberlin's conserved quadratic form lp² + bp² − f·lp·bp")
def ex_5_3():
    A, B, f = svf_state_space(1000.0, 1e12, 48_000)
    A[0, 0] = 0.0
    M, _ = SemiImplicitEuler().discretize(A, B, 1.0)
    x0 = np.array([1.0, 0.0])

    def inv(x):
        return x[1] ** 2 + x[0] ** 2 - f * x[0] * x[1]

    Mn = np.linalg.matrix_power(M, 1_000_000)
    x1 = Mn @ x0
    traj = SemiImplicitEuler().run(A, B, 1.0, np.zeros(48), x0)
    e = traj[:, 0] ** 2 + traj[:, 1] ** 2
    print(f"  invariant after 10⁶ steps: {inv(x1):.12f} (start {inv(x0):.12f})")
    print(f"  naive energy lp²+bp² over one cycle: {e.min():.6f} … {e.max():.6f} (± f/2 = ±{f/2:.6f})")
    expect(abs(inv(x1) - inv(x0)) < 1e-8, "shadow energy conserved")
    expect(abs((e.max() - e.min()) / 2 - f / 2) < 0.01, "naive energy wobbles by ≈ f/2")


@example("5.4", "exact discrete response vs the scorecard's coarse sweep")
def ex_5_4():
    sr, q = 48_000, 0.707
    res = {}
    for fc in (1000.0, 2000.0):
        lp = lambda fr, fc=fc: svf_response(fc, q, sr, [fr])[0]
        g0 = abs(lp(1.0))
        f3 = bisect(lambda fr: abs(lp(fr)) - g0 / math.sqrt(2), 100.0, 10_000.0)
        res[fc] = f3
        print(f"  fc = {fc:.0f}: exact LP −3 dB at {f3:.1f} Hz; |LP(fc)| = {abs(lp(fc)):.4f}; "
              f"|BP(fc)| = {abs(svf_response(fc, q, sr, [fc], tap=0)[0]):.4f}")
    grid = np.logspace(1.5, 3.8, 40)
    print(f"  scorecard grid neighbours of 1 kHz: {grid[25]:.1f}, {grid[26]:.1f} Hz → it reports 943")
    print(f"  exact cutoff ratio 2k/1k: {res[2000.0] / res[1000.0]:.4f} (scorecard: 2.26, grid-limited)")
    bp8 = abs(svf_response(1000.0, 8.0, sr, [1000.0], tap=0)[0])
    print(f"  Q = 8: |BP(fc)| = {bp8:.4f}  (continuous theory: Q)")
    expect(abs(res[1000.0] - 1000) < 25, "−3 dB within 2.5% of fc")
    expect(abs(bp8 - 8) < 0.05, "BP peak gain ≈ Q")


@example("5.5", "damped oscillator: ringing decays with τ = 2Q/ω0")
def ex_5_5():
    sr, fc, q = 48_000, 1000.0, 8.0
    A, B, _ = svf_state_space(fc, q, sr)
    M, _ = SemiImplicitEuler().discretize(A, B, 1.0)
    lam = np.linalg.eigvals(M)
    tau_eig = -1 / (sr * math.log(abs(lam[0])))
    x = np.zeros(2400); x[0] = 1.0
    _, bp, _ = sim.svf_process(x, sr, fc, q)
    pk = [i for i in range(1, len(bp) - 1) if bp[i] > bp[i - 1] and bp[i] >= bp[i + 1] and bp[i] > 0]
    slope = np.polyfit(np.array(pk) / sr, np.log(bp[pk]), 1)[0]
    tau_cont = 2 * q / (2 * math.pi * fc)
    print(f"  τ continuous 2Q/ω0 = {tau_cont*1e3:.4f} ms; from eig(M) = {tau_eig*1e3:.4f} ms; "
          f"fit to impulse peaks = {-1/slope*1e3:.4f} ms")
    print(f"  energy decay rate γ = ω0/Q = {2*math.pi*fc/q:.1f} s⁻¹; ringing at "
          f"{fc*math.sqrt(1-1/(4*q*q)):.2f} Hz (ω0·√(1−1/4Q²))")
    expect(abs(tau_eig / tau_cont - 1) < 0.02 and abs(-1 / slope / tau_eig - 1) < 0.01, "decay time")


@example("5.6", "kT/C: integrated Johnson noise across C is independent of R")
def ex_5_6():
    C = 1e-9
    fgrid = np.logspace(-3, 14, 400_001)
    for R in (1e3, 10e3, 100e3):
        psd = 4 * K_B * T0 * R / (1 + (2 * math.pi * fgrid * R * C) ** 2)
        v2 = float(np.sum(0.5 * (psd[1:] + psd[:-1]) * np.diff(fgrid)))
        print(f"  R = {R/1e3:5.0f} kΩ: ∫4kTR|H|² df → {math.sqrt(v2)*1e6:.4f} µV rms")
        expect(abs(v2 / (K_B * T0 / C) - 1) < 1e-3, "v² = kT/C")
    print(f"  √(kT/C) at 1 nF = {math.sqrt(K_B*T0/C)*1e6:.4f} µV; ½C⟨v²⟩ = ½kT (equipartition)")


@example("5.7", "OTA-C integrator: Iabc for a 1 kHz cutoff and its 1/T drift")
def ex_5_7():
    fc, C, att = 1000.0, 1e-9, 1 / 100
    i_abc = 2 * vt() * 2 * math.pi * fc * C / att
    drift = cents(T0 / (T0 + 10), 1.0)
    print(f"  ωc = att·gm/C, gm = Iabc/2VT → Iabc = {i_abc*1e6:.2f} µA (C = 1 nF, input ÷100)")
    print(f"  at fixed Iabc, +10 K moves fc by {drift:+.2f} cents (gm ∝ 1/T)")
    expect(abs(i_abc - 32.48e-6) < 0.1e-6, "Iabc")


# ===========================================================================
# Chapter 6 — OTA VCA, noise, headroom
# ===========================================================================

@example("6.1", "OTA gm = Iabc/2VT and tanh third harmonic; diode linearization")
def ex_6_1():
    ota = OTA(i_abc=1e-3)
    h = 1e-7
    gm_num = (ota(np.array([h])) - ota(np.array([-h])))[0] / (2 * h)
    print(f"  gm numeric {gm_num*1e3:.4f} mS vs Iabc/2VT {ota.gm()*1e3:.4f} mS")
    expect(abs(gm_num / ota.gm() - 1) < 1e-6, "gm")
    print("  input peak   HD3 (FFT)    x²/12 (small-signal)")
    for a in (5e-3, 10e-3, 20e-3, 50e-3):
        hs = harmonics(ota, a)
        x = a / (2 * vt())
        print(f"  {a*1e3:5.0f} mV   {hs[2]/hs[0]*100:8.4f} %   {x*x/12*100:8.4f} %")
        if a <= 20e-3:
            expect(abs(hs[2] / hs[0] / (x * x / 12) - 1) < 0.05, "HD3 ≈ x²/12")
    hv = harmonics(IdealVCA(2.5), 5.0)
    print(f"  scorecard IdealVCA(CV=2.5 V): gain {hv[0]/5:.3f}, HD3 {hv[2]/hv[0]:.1e} (no physics, no distortion)")
    lin = LinearizedOTA(i_abc=1e-3, i_d=1e-3, r_in=10e3)
    hl = harmonics(lin, 4.0)                     # 4 V peak → 0.4 mA, 80 % of I_D/2
    hm = harmonics(LinearizedOTA(i_abc=1e-3, i_d=1e-3, r_in=10e3, vt_ratio=T0 / (T0 + 3)), 4.0)
    print(f"  linearized, 4 V into 10 kΩ: HD3 = {hl[2]/hl[0]*100:.2e} %; "
          f"diodes 3 K cooler than the pair: HD3 = {hm[2]/hm[0]*100:.4f} %")
    expect(hl[2] / hl[0] < 1e-10, "exact cancellation when VTs match")


@example("6.2", "VCA SINAD optimum: distortion = noise/√2 at the best input level")
def ex_6_2():
    bw, i_abc = 20e3, 1e-3
    n_r = johnson_vrms(220.0, bw)                # attenuator bottom leg
    n_shot = shot_irms(i_abc, bw) / OTA(i_abc).gm()   # √(2q·Iabc·B) output, referred by gm
    c3 = 1 / (12 * (2 * vt()) ** 2)              # HD3 peak = c3·A³
    for label, n in (("fundamental (Johnson 220 Ω + ideal shot)", math.hypot(n_r, n_shot)),
                     ("with 30 nV/√Hz excess (assumed real part)", math.hypot(n_r, n_shot, 30e-9 * math.sqrt(bw)))):
        a_opt = (n / c3) ** (1 / 3)
        sinad = (a_opt / math.sqrt(2)) / math.sqrt(n * n + (c3 * a_opt**3) ** 2 / 2)
        # brute-force check of the closed form
        grid = np.logspace(-4, -1, 20001)
        s = (grid / math.sqrt(2)) / np.sqrt(n * n + (c3 * grid**3) ** 2 / 2)
        print(f"  {label}: N = {n*1e6:.3f} µV rms → A* = {a_opt*1e3:.2f} mV peak, SINAD* = {db(sinad):.1f} dB "
              f"(grid max {db(s.max()):.1f} dB @ {grid[s.argmax()]*1e3:.2f} mV)")
        expect(abs(grid[s.argmax()] / a_opt - 1) < 2e-3, "closed-form optimum A* = (N/c)^(1/3)")
        expect(abs(db(sinad) - db(a_opt / (math.sqrt(3) * n))) < 1e-9, "SINAD* = A*/(√3·N)")


@example("6.3", "chain SNR budget: the OTA input node is the bottleneck")
def ex_6_3():
    bw = 20e3
    sig = 5 / math.sqrt(2)
    buf_n = 18e-9 * math.sqrt(bw)                # TL07x datasheet-typical e_n, unity noise gain
    print(f"  input buffer: {sig:.2f} V rms over {buf_n*1e6:.2f} µV → {db(sig/buf_n):.1f} dB")
    a = 30e-3
    n = math.hypot(johnson_vrms(220.0, bw), 30e-9 * math.sqrt(bw))
    print(f"  OTA input at {a*1e3:.0f} mV peak over {n*1e6:.2f} µV → {db(a/math.sqrt(2)/n):.1f} dB "
          f"(HD3 {((a/(2*vt()))**2/12)*100:.2f} %)")
    floor = 1e-6
    print(f"  scorecard 'DR' = 20·log10(1/{floor:g}) = {db(1/floor):.0f} dB: a clamp, not a noise floor")
    expect(db(sig / buf_n) - db(a / math.sqrt(2) / n) > 30, "OTA node dominates")


# ===========================================================================
# Chapter 7 — LFO
# ===========================================================================

@example("7.1", "LFO range, charge current, and capacitor leakage asymmetry")
def ex_7_1():
    C, vth = 1e-6, 5.0
    lo, hi = 0.05, 30.0
    print(f"  {lo}–{hi} Hz = {math.log2(hi/lo):.2f} octaves; I = 4·C·Vth·f = "
          f"{4*C*vth*lo*1e6:.1f} µA … {4*C*vth*hi*1e6:.0f} µA (C = 1 µF, Vth = 5 V)")
    i = 4 * C * vth * lo
    for leak in (100e-12, 0.1e-6):
        osc = RelaxationVCO.from_current(i, C, vth, leak=leak)
        _, _, sq = osc.render(5 / lo, 1000.0)
        duty = float(np.mean(sq[: int(round(4 * osc.period() * 1000.0))] > 0))   # exactly 4 periods
        T_pred = (i * i) / (i * i - leak * leak) / lo
        print(f"  leak {leak*1e9:7.1f} nA: duty {duty*100:6.2f} % (pred {(i+leak)/(2*i)*100:6.2f} %), "
              f"period {osc.period():.4f} s (pred {T_pred:.4f})")
        expect(abs(osc.period() - T_pred) < 1e-9, "period I²/(I²−leak²)/f")
        expect(abs(duty - (i + leak) / (2 * i)) < 0.001, "duty (I+leak)/2I (the slower ramp is high)")


@example("7.2", "zero-crossing frequency estimator: quantization bound and interpolation")
def ex_7_2():
    sr, f, dur = 1000.0, 7.3, 10.0
    t, tri, _ = PhaseVCO(f).render(dur, sr)
    raw = sim.measure_freq(t, tri)
    y = tri - np.mean(tri)
    k = np.where((y[:-1] < 0) & (y[1:] >= 0))[0]
    tc = t[k] + (-y[k]) / (y[k + 1] - y[k]) / sr
    interp = 1 / np.mean(np.diff(tc))
    bound = 1 / sr / (tc[-1] - tc[0])
    print(f"  raw  {raw:.6f} Hz, rel err {abs(raw/f-1):.2e} (bound 1/(sr·span) = {bound:.2e})")
    print(f"  interpolated {interp:.9f} Hz, rel err {abs(interp/f-1):.2e}")
    expect(abs(raw / f - 1) <= bound * 1.01, "raw error within quantization bound")
    expect(abs(interp / f - 1) < 1e-9, "linear interpolation is exact on a linear ramp")


@example("7.3", "vibrato through 1 V/oct: exponential FM shifts the mean pitch")
def ex_7_3():
    a = 0.05                                      # ±50 mV LFO into the pitch CV
    th = np.linspace(0, 2 * math.pi, 100_000, endpoint=False)
    mean = float(np.mean(2 ** (a * np.sin(th))))
    z = a * LN2
    i0 = sum((z / 2) ** (2 * k) / math.factorial(k) ** 2 for k in range(20))
    print(f"  depth ±{a*1200:.0f} cents; at 440 Hz: +{440*(2**a-1):.2f} / −{440*(1-2**-a):.2f} Hz")
    print(f"  ⟨2^(a·sin)⟩ = {mean:.8f} = I0(a·ln2) = {i0:.8f} → mean pitch +{cents(mean, 1):.3f} cents")
    expect(abs(mean - i0) < 1e-12, "Bessel I0 identity")


# ===========================================================================
# Chapter 8 — the voice, in the frequency domain
# ===========================================================================

def voice(duration=1.5, sr=44_100.0, with_vca=True):
    t = np.arange(int(duration * sr)) / sr
    _, tri, _ = sim.simulate_triangle_vco(220.0, duration, sr, amp=1.0)
    lp, _, _ = sim.svf_process(tri, sr, 800.0, 1.2)
    if not with_vca:
        return lp
    lfo = 0.5 + 0.5 * np.sin(2 * math.pi * 4.0 * t)
    return lp * np.array([sim.ota_vca_gain(c) for c in 1.0 + 4.0 * lfo])


@example("8.1", "spectral peak: bin quantization and parabolic interpolation")
def ex_8_1():
    sr = 44_100.0
    out = voice(1.0)
    w = out[int(0.2 * sr): int(0.2 * sr) + 4096]
    spec = np.abs(np.fft.rfft(w * np.hanning(4096)))
    k = int(np.argmax(spec[1:])) + 1
    a, b, c = np.log(spec[k - 1: k + 2])
    delta = 0.5 * (a - c) / (a - 2 * b + c)
    f_raw, f_int = k * sr / 4096, (k + delta) * sr / 4096
    print(f"  bin width {sr/4096:.2f} Hz; argmax bin → {f_raw:.1f} Hz; parabolic → {f_int:.2f} Hz")
    expect(abs(f_raw - 215.3) < 0.1 and abs(f_int - 220) < 1.0, "interpolation recovers 220 Hz")


@example("8.2", "harmonic levels after the VCF = triangle series × exact H(z)")
def ex_8_2():
    sr = 44_100.0
    lp = voice(1.5, with_vca=False)[int(0.5 * sr): int(1.5 * sr)]
    spec = np.abs(np.fft.rfft(lp)) * 2 / len(lp)
    print("  n   f (Hz)  measured dB   predicted dB  (8/π²n² · |H_LP|)")
    for n in (1, 3, 5, 7):
        fn = 220 * n
        pred = 8 / (math.pi**2 * n * n) * abs(svf_response(800.0, 1.2, sr, [fn])[0])
        print(f"  {n}  {fn:6d}   {db(spec[fn]):9.3f}    {db(pred):9.3f}")
        expect(abs(db(spec[fn]) - db(pred)) < 0.05, "linear-systems prediction")


@example("8.3", "LFO → VCA is AM: sidebands at 220 ± 4 Hz, level m/2 (VCA is after the VCF)")
def ex_8_3():
    sr = 44_100.0
    y = voice(1.5)[int(0.5 * sr): int(1.5 * sr)]
    spec = np.abs(np.fft.rfft(y)) * 2 / len(y)
    m = 0.4 / 0.6                                  # gain = 0.6 + 0.4·sin = 0.6·(1 + m·sin)
    H = lambda fr: abs(svf_response(800.0, 1.2, sr, [fr])[0])
    for fs in (216, 224):
        meas = db(spec[fs] / spec[220])
        wrong = db(m / 2 * H(fs) / H(220))
        print(f"  sideband {fs} Hz: {meas:+.4f} dB re carrier (m/2 = {db(m/2):+.4f}; "
              f"if the VCF came after the VCA: {wrong:+.4f})")
        expect(abs(meas - db(m / 2)) < 0.01, "AM sideband level m/2, unfiltered")


# ===========================================================================
# Chapter 9 — music-scene electronics
# ===========================================================================

@example("9.1", "guitar pickup into 1 MΩ vs Eurorack 100 kΩ vs 10 kΩ")
def ex_9_1():
    L, Rc, Cc = 2.5, 7e3, 600e-12                  # assumed single-coil + cable
    f_lc = 1 / (2 * math.pi * math.sqrt(L * Cc))
    freqs = np.logspace(2, 4.5, 2000)
    print(f"  LC resonance 1/(2π√LC) = {f_lc:.0f} Hz")
    peaks = {}
    for rl in (1e6, 100e3, 10e3):
        c = (Circuit().V("VP", "a", "0", 1).R("RC", "a", "b", Rc).L("LP", "b", "out", L)
             .C("CC", "out", "0", Cc).R("RL", "out", "0", rl))
        mag = np.array([abs(c.h("out", f)) for f in freqs])
        i = int(np.argmax(mag))
        peaks[rl] = db(mag[i] / mag[0])
        g5k = db(abs(c.h("out", 5000.0)) / mag[0])
        print(f"  load {rl/1e3:6.0f} kΩ: peak {peaks[rl]:+6.2f} dB at {freqs[i]:6.0f} Hz; @5 kHz {g5k:+6.2f} dB")
    expect(peaks[1e6] > 6 and peaks[100e3] < peaks[1e6] - 6 and peaks[10e3] < 0.1, "loading kills the resonance")


@example("9.2", "DJ crossfader laws: linear vs constant-power")
def ex_9_2():
    x = 0.5
    lin = (1 - x, x)
    cp = (math.cos(x * math.pi / 2), math.sin(x * math.pi / 2))
    for name, (ga, gb) in (("linear", lin), ("constant-power", cp)):
        unc = 10 * math.log10(ga**2 + gb**2)
        cor = db(ga + gb)
        print(f"  {name:15s} centre: uncorrelated {unc:+.2f} dB, identical tracks {cor:+.2f} dB")
    xs = np.linspace(0, 1, 101)
    expect(np.allclose(np.cos(xs * math.pi / 2) ** 2 + np.sin(xs * math.pi / 2) ** 2, 1), "cos² + sin² = 1")


@example("9.3", "RIAA playback curve from its three time constants")
def ex_9_3():
    t1, t2, t3 = 3180e-6, 318e-6, 75e-6
    H = lambda f: abs((1 + 2j * math.pi * f * t2) / ((1 + 2j * math.pi * f * t1) * (1 + 2j * math.pi * f * t3)))
    g20, g20k = db(H(20) / H(1000)), db(H(20e3) / H(1000))
    print(f"  re 1 kHz: 20 Hz {g20:+.2f} dB, 20 kHz {g20k:+.2f} dB; corners "
          f"{1/(2*math.pi*t1):.2f}, {1/(2*math.pi*t2):.1f}, {1/(2*math.pi*t3):.0f} Hz")
    expect(19.0 < g20 < 19.6 and -20.0 < g20k < -19.3, "RIAA ≈ ±19.5 dB")


@example("9.4", "symmetric clipping → odd harmonics; asymmetric → even too")
def ex_9_4():
    for tf in (SymmetricClip(), AsymmetricClip()):
        hs = harmonics(tf, 0.5)
        print(f"  {type(tf).__name__:15s} h2/h1 = {hs[1]/hs[0]*100:8.4f} %, h3/h1 = {hs[2]/hs[0]*100:7.3f} %")
    expect(harmonics(SymmetricClip(), 0.5)[1] < 1e-12, "odd transfer → no even harmonics")
    expect(harmonics(AsymmetricClip(), 0.5)[1] / harmonics(AsymmetricClip(), 0.5)[0] > 0.01, "bias → H2")


# ===========================================================================
# Chapter 10 — simulation to bench
# ===========================================================================

@example("10.1", "Monte Carlo: what tolerance does to f(CV=0) and the octave scale")
def ex_10_1():
    rng = np.random.default_rng(10)
    n = 200_000
    R, C, R1, Rf = (v * (1 + tol * rng.uniform(-1, 1, n)) for v, tol in
                    ((100e3, 0.01), (10e-9, 0.05), (10e3, 0.01), (20e3, 0.01)))
    f = Rf / (4 * R * C * R1)
    c = 1200 * np.log2(f / 500.0)
    print(f"  f(CV=0) spread: σ = {c.std():.1f} cents, 99.9th pct |err| = {np.percentile(np.abs(c), 99.9):.0f} cents")
    k = 1 + 0.01 * rng.uniform(-1, 1, n)           # 1 % scaling resistor → 1 % volts/octave
    print(f"  1 % scale resistor: worst error at 5 octaves = {1200*5*np.max(np.abs(k-1)):.0f} cents "
          "→ a scale trimmer is mandatory")
    rss = 1200 / LN2 * math.sqrt(0.05**2 / 3 + 3 * 0.01**2 / 3)
    print(f"  first-order RSS prediction σ = (1200/ln2)·√(Σ tolᵢ²/3) = {rss:.1f} cents")
    expect(abs(c.std() - rss) < 1.5, "RSS of uniform tolerances predicts σ")


@example("10.2", "two-point scale/offset trim recovers the octave law")
def ex_10_2():
    true_s, true_o, fref = 0.987, 0.31, 100.0      # octaves/V and offset (octaves)
    meas = lambda cv: fref * 2 ** (true_s * cv + true_o)
    c1, c2 = 1.0, 4.0
    s = math.log2(meas(c2) / meas(c1)) / (c2 - c1)
    o = math.log2(meas(c1) / fref) - s * c1
    print(f"  measured at CV {c1:.0f} and {c2:.0f} V → scale {s:.6f} oct/V, offset {o:.6f} oct")
    print(f"  untrimmed error at 5 V: {1200*((true_s-1)*5 + true_o):+.1f} cents; trim = ×{1/s:.5f}, −{o:.4f} oct")
    expect(abs(s - true_s) < 1e-12 and abs(o - true_o) < 1e-12, "two-point solve is exact on the model")


@example("10.3", "stiff RC under SPICE's integrators: trap rings, BE/Gear damps")
def ex_10_3():
    A, B = np.array([[-1.0]]), np.array([[1.0]])   # λ = −1/RC, normalized
    h = 100.0                                       # timestep = 100·RC
    print("  method                      amplification per step (exact e^(−100) ≈ 0)")
    amp = {}
    for st in STEPPERS:
        M, _ = st.discretize(A, B, h)
        amp[st.name] = float(M[0, 0])
        print(f"  {st.name:26s}  {amp[st.name]:+.4g}")
    expect(amp["trapezoidal"] < -0.95, "trap: −(1−h/2)/(1+h/2) → sign-flipping ringing")
    expect(0 < amp["backward Euler"] < 0.01, "BE: L-stable")
    expect(abs(amp["forward Euler"]) > 1, "FE: unstable")


@example("10.4", "netlist pitfalls the MNA view explains")
def ex_10_4():
    bad = Circuit().V("BFREQ", "0", "0", 1.0).R("R1", "a", "0", 1e3).V("V1", "a", "0", 1.0)
    Y, _, _ = bad.system(1.0)
    print(f"  source from node 0 to node 0 (old ch04 BFREQ): matrix {Y.shape}, rank {np.linalg.matrix_rank(Y)}")
    expect(np.linalg.matrix_rank(Y) < Y.shape[0], "singular")
    flo = Circuit().V("V1", "a", "0", 1.0).C("C1", "a", "mid", 1e-9).C("C2", "mid", "0", 1e-9)
    Yd, _, _ = flo.system(0.0)
    print(f"  node between two caps at DC (no DC path): rank {np.linalg.matrix_rank(Yd)} of {Yd.shape[0]}")
    expect(np.linalg.matrix_rank(Yd) < Yd.shape[0], "floating node")
    orig = Circuit.from_netlist("VIN in 0 AC 1\nRIN in n1 10k\nL1 n1 n2 1.5915\nC1 n2 0 15.915n\nR1 n2 0 1.414k\n")
    fixed = Circuit.from_netlist((CIRCUITS / "ch05-vcf.cir").read_text())
    L, C, rin, r1 = 1.5915, 15.915e-9, 10e3, 1.414e3          # H = 1/(a s² + b s + c)
    a, b, c0 = L * C, L / r1 + rin * C, 1 + rin / r1
    print(f"  shipped values: fn = {math.sqrt(c0/a)/(2*math.pi):.0f} Hz, Q = {math.sqrt(a*c0)/b:.3f}, "
          f"DC gain {db(1/c0):+.2f} dB")
    for name, c in (("shipped ch05 (10k + 1.414k shunt)", orig), ("fixed ch05 (14.142k series)", fixed)):
        hf = lambda f, c=c: c.h("n2", f)
        f3 = f_minus3db(hf, 1.0, 1e6)
        print(f"  {name:34s}: DC {db(abs(hf(1.0))):+6.2f} dB, −3 dB at {f3:7.1f} Hz")
    expect(abs(f_minus3db(lambda f: fixed.h("n2", f), 1.0, 1e6) - 1000) < 1.0, "fixed netlist: −3 dB at 1 kHz")
    ranks = []
    for cir in sorted(CIRCUITS.glob("*.cir")):
        Yc, _, _ = Circuit.from_netlist(cir.read_text()).system(1e3)
        ranks.append(np.linalg.matrix_rank(Yc) == Yc.shape[0])
    print(f"  all {len(ranks)} course netlists nonsingular at 1 kHz (B-sources skipped): {all(ranks)}")
    expect(all(ranks), "every course netlist is well-posed")


@example("X", "numbers quoted in THEORY.md exercise answers")
def ex_answers():
    def pickup_q(r_load, L=2.5, Rc=7e3, C=600e-12):
        return 1 / ((1 / math.sqrt(L * C)) * (L / r_load + Rc * C))

    ans = {
        "1.1 full-power BW, 5 V peak (kHz)": 13e6 / (2 * math.pi * 5) / 1e3,
        "1.2 buffer phase margin, 2nd pole 10 MHz (deg)": 90 - math.degrees(math.atan(3e6 / 10e6)),
        "1.3 dBu − dBV offset (dB)": db(1 / 0.7746),
        "2.1 4-input mixer: 3 mV × NG 5 → cents": 3e-3 * 5 * 1200,
        "2.2 leak/GBW phase-cancel frequency (Hz)": math.sqrt(1 / (2 * math.pi * 2e5 * 1e-4) * 3e6),
        "3.1 dlnIs/dT, Eg = 1.12 eV (1/K)": (3 + 1.12 / vt()) / T0,
        "3.1 0.1 K gradient → offset (cents)": cents(math.exp(0.1 * (3 + 1.12 / vt()) / T0), 1),
        "3.2 1 Ω at 1 mA (cents)": 1200 * 1e-3 / (vt() * LN2),
        "5.1 Q=0.5 stability limit fc/sr": math.asin((-2 + math.sqrt(8)) / 2) / math.pi,
        "5.1 fc = sr/4 needs Q >": 2 * math.sqrt(2) / (4 - 2),
        "5.3 √(kT/100 pF) (µV)": math.sqrt(K_B * T0 / 100e-12) * 1e6,
        "5.3 SNR of 10 Vpp ÷100 vs kT/C (dB)": db(0.05 / math.sqrt(2) / math.sqrt(K_B * T0 / 100e-12)),
        "6.1 HD3 next order at 50 mV (%)": (lambda X: X * X / 12 * (1 - X * X / 4) * 100)(0.05 / (2 * vt())),
        "7.1 linear pot: fraction of travel below 1 Hz (%)": (1 - 0.05) / (30 - 0.05) * 100,
        "9.1 pickup Q at 1 MΩ": pickup_q(1e6),
        "9.1 pickup Q at 100 kΩ": pickup_q(100e3),
        "9.2 required CMRR (dB)": db(10 ** (9.19 / 20) / (5 / math.sqrt(2) * 1e-4)),
        "10.2 trap ringing steps to 1 % at z = −100": math.log(0.01) / math.log(49 / 51),
        "10.3 0.5 K gradient → offset (cents)": cents(math.exp(0.5 * (3 + 1.12 / vt()) / T0), 1),
    }
    for k, v in ans.items():
        print(f"  {k:52s} {v:10.4g}")
    hs = harmonics(OTA(), 0.05)
    print(f"  {'6.1 HD3 at 50 mV by FFT (%)':52s} {hs[2]/hs[0]*100:10.4g}")
    M = lambda f, q: np.array([[1 - f / q, -f], [f * (1 - f / q), 1 - f * f]])
    rho = lambda f, q: max(abs(np.linalg.eigvals(M(f, q))))
    f_lim = 2 * math.sin(math.pi * ans["5.1 Q=0.5 stability limit fc/sr"])
    expect(rho(f_lim * 0.999, 0.5) < 1 < rho(f_lim * 1.001, 0.5), "Jury limit f² + 2f/Q = 4 at Q = 0.5")
    expect(rho(math.sqrt(2), 1.45) < 1 < rho(math.sqrt(2), 1.38), "fc = sr/4 needs Q > √2")
    expect(abs(ans["6.1 HD3 next order at 50 mV (%)"] - hs[2] / hs[0] * 100) < 0.5, "next-order HD3 closer")


# ---------------------------------------------------------------------------

def main() -> int:
    failed = []
    for tag, title, fn in EXAMPLES:
        print(f"\n== ch{tag} {title} ==")
        try:
            fn()
            print(f"  [PASS] ch{tag}")
        except Exception as e:  # noqa: BLE001 — report and keep going
            failed.append(tag)
            print(f"  [FAIL] ch{tag}: {e}")
    print("\n" + "=" * 60)
    print(f"THEORY EXAMPLES: {len(EXAMPLES) - len(failed)}/{len(EXAMPLES)} passed")
    print("=" * 60)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
