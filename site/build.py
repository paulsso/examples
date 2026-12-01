#!/usr/bin/env python3
"""Build the course website.

    python3 site/build.py                 # -> _site/
    python3 site/build.py --out /tmp/www  # elsewhere
    python3 site/build.py --serve         # build, then serve on http://localhost:8000

The build fails (exit 1) on any broken internal link or #anchor.
"""

from __future__ import annotations

import argparse
import functools
import http.server
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from ssg.build import BuildError, build  # noqa: E402
from ssg.config import load_config  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=HERE.parent / "_site", help="output directory (default: _site/)")
    ap.add_argument("--config", type=Path, default=HERE / "site.toml")
    ap.add_argument("--no-strict", action="store_true", help="report broken links but still write the site")
    ap.add_argument("--serve", action="store_true", help="serve the output after building")
    ap.add_argument("--port", type=int, default=8000)
    args = ap.parse_args(argv)

    t0 = time.perf_counter()
    try:
        site = build(HERE.parent, load_config(args.config), args.out, strict=not args.no_strict)
    except BuildError as e:
        print(f"site build failed: {e}", file=sys.stderr)
        return 1
    for p in getattr(site, "problems", []):
        print(f"warning: {p}", file=sys.stderr)
    n_src = sum(len(c.sources) for c in site.courses)
    print(f"built {len(site.pages)} pages ({len(site.courses)} courses, {n_src} source files) "
          f"into {args.out} in {time.perf_counter() - t0:.1f} s")

    if args.serve:
        handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(args.out))
        with http.server.ThreadingHTTPServer(("127.0.0.1", args.port), handler) as httpd:
            print(f"serving on http://localhost:{args.port}/  (Ctrl-C to stop)")
            try:
                httpd.serve_forever()
            except KeyboardInterrupt:
                pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
