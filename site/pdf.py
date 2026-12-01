#!/usr/bin/env python3
"""Typeset each course as a PDF textbook.

    python3 site/pdf.py                        # every course -> _pdf/<course>.pdf
    python3 site/pdf.py python-audio rust-embedded
    python3 site/pdf.py --with-source          # add the source files as Appendix C
    python3 site/pdf.py --paper letter

The theory is the main text: Introduction and Chapters 1..N, then
Appendix A (running the course), Appendix B (code reference) and a numbered
Bibliography. The PDF has no hyperlinks: references inside the book print as
"(p. 41)", and web pages, other courses and the source code are cited as
bibliography entries "[n]" with their URLs in print.
Needs WeasyPrint: pip install -r site/requirements-pdf.txt
"""

from __future__ import annotations

import argparse
import statistics
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from ssg.book import PAPER_SIZES, assemble, render_pdf  # noqa: E402
from ssg.build import Site  # noqa: E402
from ssg.config import load_config  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("courses", nargs="*", help="course directories (default: all in site.toml)")
    ap.add_argument("--out", type=Path, default=HERE.parent / "_pdf", help="output directory (default: _pdf/)")
    ap.add_argument("--config", type=Path, default=HERE / "site.toml")
    ap.add_argument("--paper", choices=sorted(PAPER_SIZES), default="a4")
    ap.add_argument("--with-source", action="store_true", help="append every source file as an appendix")
    ap.add_argument("--html", action="store_true", help="also write the print HTML next to each PDF (debugging)")
    args = ap.parse_args(argv)

    try:
        import weasyprint  # noqa: F401
    except ImportError:
        print("site/pdf.py needs WeasyPrint: python3 -m pip install -r site/requirements-pdf.txt", file=sys.stderr)
        return 2

    site = Site(HERE.parent, load_config(args.config))
    site.discover()
    site.prepare()  # course titles, summaries and chapter counts
    known = {c.dir for c in site.courses}
    wanted = args.courses or [c.dir for c in site.courses]
    unknown = [c for c in wanted if c not in known]
    if unknown:
        print(f"unknown course(s): {', '.join(unknown)}; known: {', '.join(sorted(known))}", file=sys.stderr)
        return 2

    rows, failed = [], False
    for cdir in wanted:
        course = site.course(cdir)
        t0 = time.perf_counter()
        book = assemble(site, course, with_source=args.with_source, paper=args.paper)
        if book.problems:
            failed = True
            print(f"{cdir}: broken links:\n  " + "\n  ".join(book.problems), file=sys.stderr)
            continue
        out = args.out / f"{cdir}.pdf"
        if args.html:
            out.parent.mkdir(parents=True, exist_ok=True)
            out.with_suffix(".html").write_text(book.html, encoding="utf-8")
        pages = render_pdf(book, out)
        rows.append((cdir, pages, out.stat().st_size, time.perf_counter() - t0))
        print(f"  {cdir:24} {pages:4d} pages  {out.stat().st_size / 1e6:5.1f} MB  {rows[-1][3]:5.1f} s", flush=True)

    if rows:
        pages = [r[1] for r in rows]
        print(f"\n{len(rows)} PDF(s) in {args.out}: {sum(pages)} pages in total, "
              f"mean {statistics.mean(pages):.1f}, median {statistics.median(pages):g}, "
              f"range {min(pages)}–{max(pages)} ({args.paper.upper()}{', with source' if args.with_source else ''})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
