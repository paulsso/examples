## Summary

The textbook for **radar-engineering**, *Radar Engineering: From the Radar Equation to Synthetic Aperture Radar*. It is an Introduction and 12 chapters in `radar-engineering/book/`, 149,500 words, typesetting to **323 A4 pages**. It was written with the course-book skill: THEORY.md is the outline, and the course module `radar.py` and the notebooks are the material.

- **Every number checked:** each chapter has a self-checking program, `book/examples/chNN.py`. It imports `radar` and checks every number and quoted output against an independent value, 125–240 checks per chapter. All randomness is seeded.
- **Exercises:** every exercise in THEORY.md is in the book, either as a worked Example or as an Exercise with a full, checked answer.
- **Concrete radars:** an S-band surveillance radar, a 77 GHz automotive FMCW sensor, an X-band SAR satellite and an airport approach radar recur throughout.
- **Cross-references:** the python-audio course and the computational-physics book are cited where they cover the same signal processing or numerics.

## Verification

- `make -C radar-engineering book-check`: 12/12 chapters pass, and every `text` block is verbatim program output.
- `make -C radar-engineering theory`: 295/295; `site/theory_check.py` ok.
- `python3 site/build.py`: no broken links or anchors (strict).
- `python3 -m unittest discover -s site/tests`: OK.
- `python3 site/pdf.py radar-engineering`: 323 pages.

## Proofreading

Three independent proofreaders read the book: A front to back, B back to front and C from the middle. They made 34, 30 and 36 findings, then cross-reviewed one another's. Five findings were rejected or withdrawn. The fixes were applied in three file ranges. The main ones:
- **One carrier convention**, `√2·Re{s e^{i2πf_c t}}`, so that |s|² is power. Chapter 5 and the module already used it; Chapters 1, 4, 6 and 7 and the Introduction now do too.
- **Numbers:**
  - Chapter 9's canceller figures are now for its own 3 GHz radar.
  - Halving the SMI loss takes about 3N, not 4N.
  - The FMCW velocity span is ±15.81 m/s.
  - Example 8.2 lost digits to cancellation; it now prints 1.0007e-07.
  - Several checks that could not fail now use relative tolerances.
- **Consistency:**
  - Chapter 1 now uses Chapter 2's closed form for the attenuated range.
  - Exercise 6.24's beat sign is reconciled with Chapter 12.
  - The Mie labels are noted against Bohren and Huffman.
  - One citation format is used throughout.
  - Every in-book cross-reference is a link.

The PDF citations that went to the wrong work ("Sherman–Morrison", "Finn and Johnson (1968)", "the Nyquist rate", "Bar-Shalom et al.") are fixed in the site code by #29.

## Errors found in the course text

The book states the correct versions.

- **FMCW velocity axis:** `fmcw_max_velocity`, `fmcw_velocity_resolution` and the `fmcw_range_doppler_map` axis use λ at the sweep start (77 GHz). After the range FFT, the chirp-to-chirp phase follows the sweep centre (79 GHz). Rates therefore read 2.6 % high, and the true span is ±15.81 m/s, not ±16.22 m/s.
- **`ambiguity_function`:** with `n_doppler` < N, it silently truncates the lag products and returns a wrong surface.
- **`mti_improvement_factor`:** it loses precision for very narrow clutter. At σ_f = 0.01 Hz it gives 159.55 dB against the true 171.08 dB.
- **Sign conventions:** THEORY.md never says that Chapter 12's FMCW code counts range rate positive when receding, while Chapter 8 counts velocity positive when closing. σ² also means per-quadrature variance in Chapter 4 but total complex power in Chapters 5 and 9.
- **THEORY.md imprecisions:**
  - **Ch 2:** the attenuated maximum range has a closed form (Lambert W).
  - **Ch 5:** the brick-wall efficiency formula holds only for Bτ < 2.86, and DOCUMENTATION's "2E/N₀" should read E/N₀.
  - **Ch 6:** stretch processing with the reference at zero delay makes every beat negative.
  - **Ch 7:** the ridge-peak bias is 3/(π²B²T).
  - **Ch 8:** the staggered-PRF range assumes closing targets.
  - **Ch 10:** the array factor is −1 at ψ = 2π for even N.
  - **Ch 12:** "4.3 range bins" are samples, and the small-angle SAR aperture formula differs slightly from the flat-beam simulation.

You approved fixing these. I'll fix them in the course with follow-up commits on this branch and keep the book consistent.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
