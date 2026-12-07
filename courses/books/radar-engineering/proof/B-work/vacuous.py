# Run a chapter program with CHECK_CLOSE instrumented: report checks whose
# tolerance is at least the size of the expected value (|want| <= 1, absolute tol).
import sys, runpy, os, io, contextlib, traceback
ex = sys.argv[1]; prog = sys.argv[2]
sys.path.insert(0, ex); os.chdir(ex)
import book_check
orig = book_check.CHECK_CLOSE
hits = []
def patched(got, want, tol, msg):
    w, t = abs(float(want)), float(tol)
    if w <= 1.0 and w > 0 and t >= 0.5 * w:
        f = sys._getframe(1)
        hits.append(f"{os.path.basename(f.f_code.co_filename)}:{f.f_lineno}: want {float(want):.4g} tol {t:.3g} got {float(got):.6g} :: {msg}")
    return orig(got, want, tol, msg)
book_check.CHECK_CLOSE = patched
with contextlib.redirect_stdout(io.StringIO()):
    try:
        runpy.run_path(prog, run_name="__main__")
    except SystemExit:
        pass
for h in hits: print(h)
