"""radar.py — the shared code of the Radar Engineering: From the Radar Equation to Synthetic Aperture Radar course.

The chapter notebooks (notebooks/chNN-*.ipynb) import this module, and
theory_examples.py checks every number THEORY.md quotes through it.
Units: SI and dB (10 log₁₀ for power, 20 log₁₀ for amplitude), as each
function's docstring says. Signals are complex baseband arrays.
"""

# ============================================================================
#  Shared core: constants, decibels, noise and complex-baseband helpers.
#  Chapter functions follow below, one block per chapter.
# ============================================================================

import numpy as np
from scipy import constants as sc
from scipy import linalg

# --- Physical constants (CODATA 2022, via scipy.constants) ------------------
C_LIGHT = sc.c                 # m/s
K_B = sc.k                     # J/K
T0 = 290.0                     # K, the IEEE reference noise temperature
R_EARTH = 6371.0e3             # m, mean Earth radius


# --- Decibels -----------------------------------------------------------------
def db10(x):
    """Power ratio in dB: 10 log₁₀ x. Vectorized."""
    return 10.0 * np.log10(np.asarray(x, dtype=float))


def db20(x):
    """Amplitude ratio in dB: 20 log₁₀ |x|. Vectorized."""
    return 20.0 * np.log10(np.abs(np.asarray(x)))


def from_db10(db):
    """Power ratio from dB: 10^(dB/10). Vectorized."""
    return 10.0 ** (np.asarray(db, dtype=float) / 10.0)


def from_db20(db):
    """Amplitude ratio from dB: 10^(dB/20). Vectorized."""
    return 10.0 ** (np.asarray(db, dtype=float) / 20.0)


def wavelength(frequency):
    """λ = c/f in metres for a carrier frequency in Hz."""
    return C_LIGHT / np.asarray(frequency, dtype=float)


# --- Noise and complex baseband -----------------------------------------------
def thermal_noise_power(bandwidth, noise_figure_db=0.0, temperature=T0):
    """Receiver noise power k T B F in watts (bandwidth in Hz, F in dB)."""
    return K_B * temperature * bandwidth * from_db10(noise_figure_db)


def complex_noise(shape, power=1.0, rng=None):
    """Circular complex Gaussian noise with E|n|² = power. Pass a seeded
    np.random.Generator for reproducible results."""
    rng = np.random.default_rng(0) if rng is None else rng
    return np.sqrt(power / 2.0) * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))


def energy(signal, dt=1.0):
    """Signal energy Σ|s|² dt."""
    return float(np.sum(np.abs(np.asarray(signal)) ** 2) * dt)


def fft_correlate(x, h):
    """Linear cross-correlation y[n] = Σ_k x[k + n] h*[k] (lags −(len h − 1) …
    len x − 1) by FFT, returned with the zero lag at index len(h) − 1.
    Equals np.correlate(x, h, "full"); this is the matched filter for h."""
    x, h = np.asarray(x, dtype=complex), np.asarray(h, dtype=complex)
    n = len(x) + len(h) - 1
    nfft = 1 << (n - 1).bit_length()
    y = np.fft.ifft(np.fft.fft(x, nfft) * np.conj(np.fft.fft(h, nfft)))
    return np.concatenate([y[nfft - (len(h) - 1):], y[:len(x)]]) if len(h) > 1 else y[:len(x)]

# <!-- CHAPTER BLOCKS -->
