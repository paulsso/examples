# Course website

A small static-site generator that turns every course in this repository
(README, course text, theory companion and source files) into one website.
It's a typeset reading site, built to be published at `edu.paulsson.dev`.

```bash
make site-deps   # once: markdown-it-py + Pygments (site/requirements.txt)
make site        # build into _site/
make site-serve  # build and serve on http://localhost:8000
make site-test   # unit tests + a full build crawled for broken links
```

The output in `_site/` is plain static files. Every link inside it is
relative, so it works at a domain root, under a sub-path, or opened straight
from disk (`file://`, search included). Nothing is fetched from third
parties: the fonts are vendored in `assets/fonts/`.

## PDF books

`site/pdf.py` typesets each course as a textbook (WeasyPrint, CSS paged
media):

| Book | From |
|---|---|
| Cover, Contents (with page numbers) | |
| Introduction, Chapters 1…N | `THEORY.md`, the main text. Each `##` is a chapter; sections before the first numbered chapter form the Introduction |
| Appendix A — Running the course | `README.md` |
| Appendix B — Code reference | `DOCUMENTATION.md`, the functions the course uses |
| Appendix C — Source files | the course's files (only with `--with-source`) |
| Bibliography | `THEORY.md`'s "Further reading", numbered, then the online resources cited |

Chapters open on a new page, with running heads, page numbers and PDF
bookmarks. Exercise answers are printed in full.

**No hyperlinks.** Every link in the Markdown becomes one of three things:
- **A reference inside the book**, printed as "Appendix B (p. 44)". File
  names in the prose become book parts: `DOCUMENTATION.md` is Appendix B,
  `THEORY.md` is "this book".
- **A citation `[n]`** of a bibliography entry, for web pages, other courses
  and the course's own source code. The entry prints its URL.
- **Plain text**, for anything else.

Authors named in the prose ("Onsager (1944)", "Kahan's summation") are
cited at their first mention in each chapter. The match needs either the
author's surname next to the entry's year, or a surname that is unique in
the bibliography. The rule is `Bibliography.autocite` in `ssg/book.py`.

```bash
make pdf-deps                        # once: WeasyPrint (+ the system Pango library)
make pdf                             # every course -> _pdf/<course>.pdf (~1.5 min)
python3 site/pdf.py python-audio     # one course
python3 site/pdf.py --paper letter   # US Letter instead of A4
python3 site/pdf.py --with-source    # add the source files (much larger, slower)
```

At A4 the books run 36–94 pages (the four quantum courses 70–80, statistical-inference 94). The layout is
`assets/book.css`; the assembly is `ssg/book.py`. For print, each font
subset is declared as its own family, because WeasyPrint draws the wrong
glyphs across `unicode-range` splits (β printed as Ä). A test guards this.

## What it produces

| Path | Page |
|---|---|
| `index.html` | Catalogue: the courses grouped into tracks (from `site.toml`) |
| `<course>/index.html` | The course README, plus a generated list of its source files |
| `<course>/documentation.html` | The course text (`DOCUMENTATION.md`) |
| `<course>/theory.html` | The theory companion (`THEORY.md`) |
| `<course>/code/<path>.html` | Each tracked source file, highlighted, with linkable line numbers (`#L42`). A Jupyter notebook (`.ipynb`) is shown as a page instead: Markdown cells as text, code cells highlighted |
| `assets/search-index.js` | Full-text search index (loaded on first search) |
| `sitemap.xml`, `robots.txt`, `404.html` | For the host |

Features:
- Reading typography: Source Serif 4 (optical sizes), Inter for the interface, JetBrains Mono for code.
- Light and dark themes: follows the system, with a manual toggle.
- Course navigation, an "On this page" rail that tracks the scroll position, and previous/next links.
- Search (press `/` or Ctrl/⌘-K), copy buttons on code, and print styles in which the exercise answers open automatically.

## Deploying

Upload the contents of `_site/` to any static host. For a host that builds
from the repository (Cloudflare Pages, Netlify, GitHub Actions …):

- build command: `pip install -r site/requirements.txt && python3 site/build.py`
- output directory: `_site`
- Python 3.11 or newer (the config parser is the standard library's `tomllib`)

Point the host's 404 handling at `404.html`. That page links from the site
root (`/`), so it works at any missing URL. If the site is ever served
under a sub-path, set `base_url` in `site.toml` to include it.

`base_url` is used only for `sitemap.xml`, canonical URLs and Open Graph
tags. Moving the site to another domain means changing that one line.

## Configuration: `site.toml`

- `[site]`: name, tagline, `base_url`, and an optional public `repo_url`.
  When `repo_url` is set, source pages get "view in repository" links.
- `[[tracks]]`: how courses are grouped on the catalogue, each with a short
  navigation label and a language label. Course titles, summaries and
  chapter counts are read from the courses themselves: the README's H1, the
  README's first paragraph, and the highest-numbered chapter heading.

**Adding a course:** add its directory to a track in `site.toml`. That's all
it takes. The build fails if the directory has no `README.md`.

## Authoring conventions the renderer relies on

The course Markdown stays GitHub-compatible. The generator adds
typesetting on top:

- **Anchors** use GitHub's slug rules, so links such as
  `DOCUMENTATION.md#chapter-3--vectorization-with-numpy` work both on
  GitHub and on the site.
- **Links** between Markdown files and to source files are rewritten to the
  site's pages. A link to a directory (`circuits/`) lands on the course's
  source-file list. The build **fails on any link or `#anchor` that doesn't
  resolve**. Use `--no-strict` to see all problems at once.
- **Inline math in backticks** is typeset as math rather than shown as code:
  - Single letters (`` `f` ``) become italic variables.
  - Spans containing math symbols (`` `J_n(β)` ``, `` `Δt·Δf ≥ 1/(4π)` ``) are
    set in the text face with real sub- and superscripts (`_n`, `_{…}`, `^k`, `^{…}`).
  - Short ASCII formulas (`` `x(t + T/2) = -x(t)` ``, `` `O(n log n)` ``) count
    as math when every word is one or two letters or a function name like
    `sin`, `log` or `max`.

  Anything with the marks of code stays code: `::`, `==`, `&`, `*`, `0x…`,
  `()`, `snake_case`, type names like `u32`. The rules and their tests are in
  `ssg/markdown.py` and `tests/test_ssg.py`.
- **Indented blocks** (four spaces, no fence) are treated as displayed
  equations, unless they clearly look like code (`;`, braces, `#include` …).
- **Fences without a language** (or with `text`) are program output and get a
  distinct style. Fences with a language are syntax-highlighted.
- `^{…}` and `_{…}` in ordinary prose become super- and subscripts.

## Layout of the generator

| File | Role |
|---|---|
| `build.py` | Command-line entry point |
| `site.toml` | Site name, URL, track grouping |
| `ssg/build.py` | `Site`: discover → route → render → check links → write |
| `ssg/pages.py` | The abstract `Page`, with `MarkdownPage`, `SourcePage`, `HomePage` and `NotFoundPage` |
| `ssg/routes.py` | `RouteTable`: repository path → site path, and link rewriting |
| `ssg/markdown.py` | Markdown rendering: anchors, links, math typesetting, search sections |
| `ssg/notebook.py` | Jupyter notebooks: to Markdown for their pages, to a percent-format script for the PDF |
| `ssg/highlight.py` | Pygments highlighting and light/dark token colours |
| `ssg/templates.py` | The page shell: navigation, contents rail, pager, search dialog |
| `pdf.py`, `ssg/book.py`, `assets/book.css` | PDF books: CLI, assembly and link policy, paged-media layout |
| `theory_check.py` | Checks a new course's `THEORY.md`: chapter format, agreement with `DOCUMENTATION.md` and `README.md`, and that every `text` block is real `make theory` output |
| `assets/` | `style.css`, `app.js`, vendored fonts (SIL OFL, licences included), favicon |
| `tests/test_ssg.py` | Unit tests and the end-to-end link crawl |

A new kind of page is one new `Page` subclass. The shell only uses the
interface (`prepare`, `title`, `body`, `headings`, `ids`, `links`,
`sections`).
