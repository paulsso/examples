"""Course books: one typeset PDF per course (cover, contents, overview,
course text, theory, and optionally the source files as an appendix).

The book reuses the website's Markdown renderer with a different link policy
(BookLinks): links between the book's own parts become in-document jumps;
links to anything else (other courses, source files) become absolute links
to the website. Layout is CSS paged media (assets/book.css) rendered by
WeasyPrint: running heads, page numbers, a contents page with page numbers,
and PDF bookmarks from the headings.
"""

from __future__ import annotations

import html
import posixpath
import re
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path, PurePosixPath
from urllib.parse import unquote

from .build import ASSETS, COURSE_DOCS, Site
from .highlight import highlight_file, pygments_light_css
from .markdown import Heading, MarkdownRenderer
from .pages import Course, esc
from .routes import _EXTERNAL, LinkRef, RouteTable

PAPER_SIZES = {"a4": "A4", "letter": "Letter"}
PART_KEYS = {"overview": "overview", "text": "text", "theory": "theory"}  # page kind -> id prefix
_TOC_SECTION = re.compile(
    r'<h2 id="[^"]*table-of-contents"[^>]*>.*?(?=<h2 |\Z)', re.S | re.I
)


@dataclass
class BookPart:
    key: str            # id prefix and anchor of the part, e.g. "theory"
    label: str          # "Course text"
    src: PurePosixPath  # repository path of the Markdown file
    title: str = ""
    body: str = ""
    headings: list[Heading] = field(default_factory=list)
    links: list[LinkRef] = field(default_factory=list)


class BookLinks:
    """LinkResolver for one course book."""

    def __init__(self, parts: dict[PurePosixPath, str], site_routes: RouteTable, site: Site):
        self.parts = parts            # repository .md path -> part key
        self.site_routes = site_routes
        self.site = site

    def resolve(self, href: str, src: PurePosixPath, page: PurePosixPath) -> tuple[str, LinkRef | None]:
        if not href or _EXTERNAL.match(href):
            return href, None
        path, _, fragment = href.partition("#")
        fragment = unquote(fragment)
        path = path.split("?", 1)[0]
        target = src if not path else PurePosixPath(posixpath.normpath(posixpath.join(posixpath.dirname(str(src)), path)))
        if target in self.parts:  # another part of this book: jump inside the PDF
            key = self.parts[target]
            anchor = f"{key}-{fragment}" if fragment else key
            return f"#{anchor}", LinkRef(page, href, page, anchor)
        joined = posixpath.join(posixpath.dirname(str(src)), path) + ("/" if path.endswith("/") else "")
        hit = self.site_routes.lookup(joined)
        if hit is not None:  # elsewhere on the website: an absolute link
            site_path, default_fragment = hit
            frag = fragment or default_fragment
            return self.site.config.absolute(str(site_path)) + (f"#{frag}" if frag else ""), None
        return href, LinkRef(page, href, None, fragment)


@dataclass
class Book:
    course: Course
    html: str
    problems: list[str]


def assemble(site: Site, course: Course, *, with_source: bool = False, paper: str = "a4") -> Book:
    """Build the print HTML for one course."""
    parts = [
        BookPart(PART_KEYS[kind], label, PurePosixPath(course.dir, name))
        for name, _out, kind, label in COURSE_DOCS
        if (site.repo / course.dir / name).is_file()
    ]
    links = BookLinks({p.src: p.key for p in parts}, site.routes, site)
    renderer = MarkdownRenderer(links, heading_anchors=False)
    page = PurePosixPath(course.dir, "book.html")
    for p in parts:
        r = renderer.render((site.repo / p.src).read_text(encoding="utf-8"), p.src, page, id_prefix=f"{p.key}-")
        p.title, p.headings, p.links = r.title, r.headings, r.links
        # The book has its own contents page; the documents' own TOCs would repeat it.
        p.body = _TOC_SECTION.sub("", r.html)
        p.headings = [h for h in p.headings if not h.id.endswith("table-of-contents")]

    ids = {p.key for p in parts} | {h.id for p in parts for h in p.headings}
    ids |= {i for p in parts for i in re.findall(r'\sid="([^"]+)"', p.body)}
    problems = [
        f"{ref.original!r} in {p.src}" + (" (no such file)" if ref.target is None else f" (no anchor #{ref.fragment})")
        for p in parts for ref in p.links
        if ref.target is None or (ref.fragment and ref.fragment not in ids)
    ]

    body = [_cover(site, course), _contents(parts, with_source and bool(course.sources))]
    for p in parts:
        body.append(
            f'<section class="part part-{p.key}" id="{p.key}" data-label="{esc(p.label)}">'
            f'<p class="part-label">{esc(p.label)}</p>\n{p.body}</section>'
        )
    if with_source and course.sources:
        body.append(_source_appendix(site, course))

    fonts_css, stacks = book_font_css()
    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{esc(course.title)}</title>
<meta name="description" content="{esc(course.summary[:300])}">
<meta name="generator" content="site/pdf.py">
<meta name="dcterms.created" content="{date.today().isoformat()}">
<style>{fonts_css}
:root {{ --serif: {stacks["Source Serif"]}, Charter, Georgia, serif;
        --sans: var(--serif);
        --mono: {stacks["JetBrains Mono"]}, "DejaVu Sans Mono", monospace; }}</style>
<link rel="stylesheet" href="book.css">
<style>@page {{ size: {PAPER_SIZES[paper]}; }}
{pygments_light_css()}</style>
</head>
<body data-course="{esc(course.cfg.short)}">
{"".join(body)}
</body>
</html>
"""
    return Book(course, doc, problems)


def book_font_css() -> tuple[str, dict[str, str]]:
    """Fonts for print, derived from the website's fonts.css.

    The website splits each face into subset files (latin, latin-ext, greek)
    joined by `unicode-range`. WeasyPrint mis-maps glyphs across such splits
    (β prints as Ä), so for print every subset file becomes a family of its
    own without a range, and ordinary fallback picks the file that has the
    glyph. Returns the CSS and, per base family, its font-family stack."""
    css = (ASSETS / "fonts.css").read_text(encoding="utf-8")
    out, stacks = [], {}
    for block in re.findall(r"@font-face\s*\{.*?\}", css, re.S):
        family = re.search(r"font-family:\s*'([^']+)'", block).group(1)
        url = re.search(r"url\(([^)]+)\)", block).group(1)
        subset = re.search(r"-(latin-ext|latin|greek-ext|greek)-", url).group(1)
        name = f"{family} {subset}"
        stacks.setdefault(family, [])
        if name not in stacks[family]:
            stacks[family].append(name)
        block = block.replace(f"'{family}'", f"'{name}'")
        out.append(re.sub(r"\s*unicode-range:[^;]*;", "", block))
    order = {"latin": 0, "latin-ext": 1, "greek": 2, "greek-ext": 3}
    stacks = {f: ", ".join(f"'{n}'" for n in sorted(v, key=lambda n: order[n.rsplit(' ', 1)[1]]))
              for f, v in stacks.items()}
    return "\n".join(out), stacks


def render_pdf(book: Book, out: Path) -> int:
    """Write the PDF; returns its page count."""
    from weasyprint import HTML  # imported here: only the PDF build needs it

    document = HTML(string=book.html, base_url=str(ASSETS) + "/").render()
    out.parent.mkdir(parents=True, exist_ok=True)
    document.write_pdf(out)
    return len(document.pages)


# ---------------------------------------------------------------------------

def _cover(site: Site, course: Course) -> str:
    url = site.config.absolute(str(course.index))
    return (
        '<section class="cover">'
        f'<p class="cover-site">{esc(site.config.name)}</p>'
        f'<h1 class="cover-title">{esc(course.title)}</h1>'
        f'<p class="cover-summary">{esc(course.summary)}</p>'
        f'<p class="cover-meta">{esc(course.cfg.lang)} · {course.chapters} chapters · {esc(course.cfg.track)}</p>'
        f'<p class="cover-url"><a href="{esc(url)}">{esc(url)}</a></p>'
        f'<p class="cover-date">{date.today():%B %Y}</p>'
        "</section>"
    )


def _contents(parts: list[BookPart], with_source: bool) -> str:
    rows = []
    for p in parts:
        chapters = "".join(
            f'<li><a href="#{esc(h.id)}">{esc(h.text)}</a></li>' for h in p.headings if h.level == 2
        )
        rows.append(
            f'<li class="toc-part"><a href="#{p.key}">{esc(p.label)}</a>'
            + (f"<ol>{chapters}</ol>" if chapters and p.key != "overview" else "")
            + "</li>"
        )
    if with_source:
        rows.append('<li class="toc-part"><a href="#source">Appendix: source files</a></li>')
    return f'<nav class="contents"><h2>Contents</h2><ol>{"".join(rows)}</ol></nav>'


def _source_appendix(site: Site, course: Course) -> str:
    files = []
    for sp in course.sources:
        text = sp.src.read_text(encoding="utf-8", errors="replace")
        code, n = highlight_file(text, sp.src.name)
        # Print has no use for the per-line links; keep the numbers as text.
        code = re.sub(r'<a href="#L\d+" aria-hidden="true" tabindex="-1">(\d+)</a>', r'<span class="lnum">\1</span>', code)
        code = re.sub(r'<span class="ln" id="L\d+">', '<span class="ln">', code)
        files.append(f'<h2 class="src-file">{esc(str(sp.path_in_course))} <span class="src-lines">{n} lines</span></h2>{code}')
    return (
        f'<section class="part part-source" id="source" data-label="Source files">'
        f'<p class="part-label">Appendix</p><h1>Source files</h1>{"".join(files)}</section>'
    )
