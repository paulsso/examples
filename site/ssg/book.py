"""Course books: one typeset PDF per course, laid out like a textbook.

    Cover · Contents
    Introduction               (the theory text's opening, before Chapter 1)
    Chapter 1 … Chapter N      (the theory: the main text of the course)
    Appendix A  Running the course   (README.md)
    Appendix B  Code reference       (DOCUMENTATION.md: the functions used)
    [Appendix C Source files]        (--with-source)
    Bibliography               (each THEORY.md's "Further reading", numbered)

The PDF contains no hyperlinks. A link in the Markdown becomes one of:
  * a cross-reference inside the book: the text plus "(p. 41)";
  * a citation "[n]" of a bibliography entry. Web pages, other courses and the
    course's own source code are bibliography entries with their URL in print;
  * plain text, for anything else.
Mentions of authors from the bibliography in the prose ("Onsager (1944)",
"Kahan's summation") get a citation at their first mention in each chapter.

Layout is CSS paged media (assets/book.css) rendered by WeasyPrint.
"""

from __future__ import annotations

import html
import posixpath
import re
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path, PurePosixPath
from urllib.parse import unquote

from .build import ASSETS, Site
from . import notebook as notebook_mod
from .highlight import highlight_file, pygments_light_css
from .markdown import MarkdownRenderer, strip_tags
from .pages import Course, esc
from .routes import _EXTERNAL, LinkRef, RouteTable

PAPER_SIZES = {"a4": "A4", "letter": "Letter"}

# The Markdown files of a course and their place in the book:
#   file -> (id prefix, anchor of the whole file, how the text refers to it)
BOOK_FILES = {
    "THEORY.md": ("", "introduction", "this book"),
    "README.md": ("run-", "appendix-a", "Appendix A"),
    "DOCUMENTATION.md": ("ref-", "appendix-b", "Appendix B"),
}

_SECTION = r'<h2 id="[^"]*{}"[^>]*>.*?(?=<h2 |\Z)'
_TOC_SECTION = re.compile(_SECTION.format("table-of-contents"), re.S | re.I)
_FURTHER_READING = re.compile(_SECTION.format("further-reading"), re.S | re.I)
_LINK = re.compile(r'<a href="(xref|url|site|plain|missing):([^"]*)"[^>]*>(.*?)</a>', re.S)
_CHAPTER = re.compile(r"^(?:Chapter\s+)?(\d+)\s*[.:—–-]+\s*(.+)$", re.S)
_YEAR = re.compile(r"\b(1[6-9]\d\d|20[0-3]\d)\b")
_YEAR_END = re.compile(r"\b(1[6-9]\d\d|20[0-3]\d)\b\)?\s*(?:[.;)]|$)")
# Bare-name citation guards (see Bibliography.autocite).
_YEAR_AFTER = re.compile(r"\s*[(,]?\s*(1[5-9]\d\d|20[0-3]\d)\b")
_EPONYM_TERMS = re.compile(r"\s+(?:rate|criterion|interval|sampling|range|frequency)\b")
_COMPOUND_NEXT = re.compile(r"[–‐-]([A-Z][\w'’]+)")
_TAG = re.compile(r"(<[^>]+>)")
# Surnames that are also everyday words: cited only next to their year.
_COMMON_WORDS = {"Little", "Young", "Long", "Hall", "Bell", "Rice", "Gray", "White", "Green",
                 "King", "Church", "Wood", "Hill", "Rose", "Price", "Cook", "Field", "Page", "Law"}


# ---------------------------------------------------------------------------
# Text utilities
# ---------------------------------------------------------------------------

def map_text(fragment: str, fn, skip: frozenset[str]) -> str:
    """Apply `fn` to the text between tags, except inside the `skip` elements."""
    out, depth = [], 0
    for part in _TAG.split(fragment):
        if part.startswith("<"):
            m = re.match(r"<(/?)([a-zA-Z][a-zA-Z0-9]*)", part)
            if m and m.group(2).lower() in skip and not part.endswith("/>"):
                depth = max(0, depth - 1) if m.group(1) else depth + 1
            out.append(part)
        else:
            out.append(fn(part) if part.strip() and depth == 0 else part)
    return "".join(out)


def _shift_headings(fragment: str, by: int) -> str:
    """h3 -> h2 (by=-1) or h2 -> h3 (by=+1), for every heading level."""
    def sub(m: re.Match) -> str:
        level = min(6, max(1, int(m.group(2)) + by))
        return f"<{m.group(1)}h{level}"
    return re.sub(r"<(/?)h([1-6])", sub, fragment)


# ---------------------------------------------------------------------------
# Bibliography
# ---------------------------------------------------------------------------

@dataclass
class BibEntry:
    n: int
    html: str
    group: str
    surnames: list[str] = field(default_factory=list)
    year: str = ""
    url: str = ""


class Bibliography:
    """Numbered references: the course's literature, then online resources."""

    ONLINE = "Online resources"

    def __init__(self) -> None:
        self.entries: list[BibEntry] = []
        self._by_url: dict[str, BibEntry] = {}
        self._by_key: dict[str, BibEntry] = {}

    # -- building -------------------------------------------------------------
    def add_work(self, entry_html: str, group: str) -> BibEntry | None:
        entry = BibEntry(len(self.entries) + 1, entry_html.strip(), group)
        entry.surnames = parse_surnames(entry.html)
        # The first year that ends a citation ("…, 2000." / "…, 1975; R. E. Tarjan …"),
        # not a volume number such as "Lecture Notes in Computer Science 1766, …".
        text = strip_tags(entry.html)
        m = _YEAR_END.search(text) or _YEAR.search(text)
        entry.year = m.group(1) if m else ""
        keys = work_keys(entry)
        for key in keys:  # the same work listed again (e.g. by two chapters, worded differently)
            if key in self._by_key:
                return self._by_key[key]
        for key in keys:
            self._by_key[key] = entry
        self.entries.append(entry)
        return entry

    def add_online(self, title: str, url: str) -> BibEntry:
        if url in self._by_url:
            return self._by_url[url]
        # Link text like "releases" or "here" says nothing in a bibliography: URL alone.
        meaningful = title and len(title.split()) >= 3 and title.rstrip("/") != url.rstrip("/")
        body = f"{esc(title)}. " if meaningful else ""
        entry = BibEntry(len(self.entries) + 1, body + f'<span class="url">{esc(url)}</span>', self.ONLINE, url=url)
        self.entries.append(entry)
        self._by_url[url] = entry
        return entry

    def load_further_reading(self, section_html: str, default_group: str = "") -> None:
        """Entries of a "Further reading" section, keeping its bold group titles."""
        group = default_group
        for m in re.finditer(r"<p><strong>(.*?)</strong></p>|<li>(.*?)</li>", section_html, re.S):
            if m.group(1) is not None:
                group = strip_tags(m.group(1)).strip()
                continue
            item = re.sub(r"</?p>", "", m.group(2))
            # A link inside a reference prints as its text and URL.
            item = _LINK.sub(lambda l: f'{l.group(3)}, <span class="url">{esc(html.unescape(l.group(2)))}</span>'
                             if l.group(1) == "url" else l.group(3), item)
            self.add_work(item, group)

    @staticmethod
    def cite(*entries: BibEntry) -> str:
        nums = ", ".join(str(n) for n in sorted({e.n for e in entries}))
        return f'<span class="cite">[{nums}]</span>'

    # -- citing authors mentioned in the prose ---------------------------------
    def autocite(self, fragment: str) -> str:
        """Cite each referenced work at its first mention in `fragment` (a chapter).

        A work is cited where its first author appears with its year ("Onsager
        (1944)", "Bender and Wu (1969)", "Bar-Shalom et al. 2001"), or, for a
        surname only one entry has, at the bare name ("Onsager's solution").
        A bare name is not a citation of that entry when the text gives another
        year ("Finn and Johnson (1968)" is not Johnson 1928), when it names an
        eponymous quantity ("the Nyquist rate"), or when it opens a compound
        name that the entry is not about ("Sherman–Morrison", "Klein–Gordon").
        Entries that share a first author and a year are told apart by which
        co-authors the text names."""
        firsts = [e.surnames[0] for e in self.entries if e.surnames]
        unique = {s for s in firsts if firsts.count(s) == 1}
        dated: list[tuple[BibEntry, re.Pattern]] = []
        bare: list[tuple[BibEntry, re.Pattern]] = []
        for e in self.entries:
            if not e.surnames:
                continue
            s = re.escape(e.surnames[0])
            if e.year:  # "Ghia, Ghia & Shin (1982)", "Onsager's exact solution (1944)"
                dated.append((e, re.compile(rf"\b{s}\b(?:et al\.|[^.;<>\[\]]){{0,80}}?\b{e.year}\b\)?")))
            if e.surnames[0] in unique and e.surnames[0] not in _COMMON_WORDS and len(e.surnames[0]) >= 4:
                bare.append((e, re.compile(rf"\b{s}(?:['’]s)?\b")))
        cited: set[int] = set()

        def coauthor_score(e: BibEntry, span: str) -> int:
            return sum(1 if o in span else -1 for o in e.surnames[1:])

        def bare_ok(e: BibEntry, after: str) -> bool:
            y = _YEAR_AFTER.match(after)
            if y and y.group(1) != e.year:
                return False
            if _EPONYM_TERMS.match(after):
                return False
            c = _COMPOUND_NEXT.match(after)
            if c:  # "Crank–Nicolson" names this entry; "Lotka–Volterra" two entries
                return c.group(1) in e.surnames or (len(e.surnames) == 1 and c.group(1) in unique)
            return True

        def fn(text: str) -> str:
            at: dict[int, list[BibEntry]] = {}  # insertion point -> entries cited there
            spans: dict[tuple[int, int], list[BibEntry]] = {}
            for e, pat in dated:
                if e.n not in cited:
                    for m in pat.finditer(text):
                        spans.setdefault(m.span(), []).append(e)
            claimed: set[int] = set()
            for (a, b), entries in sorted(spans.items()):
                best = max(coauthor_score(e, text[a:b]) for e in entries)
                for e in entries:
                    if e.n not in claimed and coauthor_score(e, text[a:b]) == best:
                        claimed.add(e.n)
                        at.setdefault(b, []).append(e)
            for e, pat in bare:
                if e.n in cited or e.n in claimed:
                    continue
                for m in pat.finditer(text):
                    if bare_ok(e, text[m.end():]):
                        claimed.add(e.n)
                        at.setdefault(m.end(), []).append(e)
                        break
            cited.update(claimed)
            for pos in sorted(at, reverse=True):
                text = text[:pos] + "\u00a0" + self.cite(*at[pos]) + text[pos:]
            return text

        skip = frozenset({"code", "pre", "h1", "h2", "h3", "h4", "h5", "h6", "var", "summary"})
        return map_text(fragment, fn, skip)

    # -- output ---------------------------------------------------------------
    def to_html(self) -> str:
        out, group = [], None
        for e in self.entries:
            if e.group != group:
                if group is not None:
                    out.append("</ol>")
                if e.group:
                    out.append(f'<p class="bib-group">{esc(e.group)}</p>')
                out.append('<ol class="bib">')
                group = e.group
            out.append(f'<li id="bib-{e.n}"><span class="bib-n">[{e.n}]</span>{e.html}</li>')
        if group is not None:
            out.append("</ol>")
        return "".join(out)


def work_keys(entry: BibEntry) -> list[str]:
    """Keys under which two listings of a reference count as the same work.

    The whole text, normalized; and, when the entry has authors, a year and an
    italic title, (first author, year, italic title): two chapters often cite one
    book with different punctuation, publisher details or comments. Editions
    differ in year, so they stay separate entries."""
    norm = lambda s: re.sub(r"[^a-z0-9]", "", strip_tags(s).lower())  # noqa: E731
    keys = [norm(entry.html)[:80]]
    title = re.search(r"<em>(.*?)</em>", entry.html, re.S)
    if entry.surnames and entry.year and title:
        t = re.sub(r"\bVol(?:ume|\.)\s*", "vol", title.group(1), flags=re.I)  # "Vol. 3" = "Volume 3"
        keys.append(f"{entry.surnames[0].lower()}|{entry.year}|{norm(t)}")
    return keys


def parse_surnames(entry_html: str) -> list[str]:
    """Author surnames of a reference written "A. B. Name, C. Other and D. Third, *Title*, …"."""
    authors = re.split(r"<em>|\"|“|«", entry_html, maxsplit=1)[0]
    authors = re.sub(r"\bet al\.?", "", strip_tags(authors))
    out = []
    for name in re.split(r",|\band\b|&", authors):
        words = [w for w in name.split() if w not in ("Jr.", "Jr", "II", "III", "IV")]
        if not words:
            continue
        last = words[-1].strip(".,;:()")
        if re.fullmatch(r"[A-Z][\w'’\-]+", last) and not re.fullmatch(r"[A-Z]\.?", last) and len(words) >= 2:
            out.append(last)
    return out


# ---------------------------------------------------------------------------
# Links: no hyperlinks in print
# ---------------------------------------------------------------------------

class BookLinks:
    """LinkResolver for one book. Marks every link with what it should become
    in print; `print_links` then rewrites the marked links."""

    def __init__(self, course_dir: str, site_routes: RouteTable, files: dict[str, tuple[str, str, str]] | None = None):
        self.files = {PurePosixPath(course_dir, f): v for f, v in (files or BOOK_FILES).items()}
        self.site_routes = site_routes
        # With book chapters THEORY.md is not printed: a link to its chapter N
        # ("THEORY.md#chapter-3--…") goes to the book's Chapter N instead.
        self.theory = PurePosixPath(course_dir, "THEORY.md")
        self.book_chapters: set[int] = set()

    def resolve(self, href: str, src: PurePosixPath, page: PurePosixPath) -> tuple[str, LinkRef | None]:
        if not href:
            return "plain:", None
        if href.startswith(("http://", "https://")):
            return "url:" + href, None
        if _EXTERNAL.match(href):  # mailto: and friends
            return "plain:", None
        path, _, fragment = href.partition("#")
        fragment = unquote(fragment)
        path = path.split("?", 1)[0]
        target = src if not path else PurePosixPath(posixpath.normpath(posixpath.join(posixpath.dirname(str(src)), path)))
        if target in self.files:  # somewhere in this book
            prefix, whole, _name = self.files[target]
            if fragment == "further-reading":  # it became the Bibliography
                return "xref:bibliography", None
            m = re.match(r"chapter-(\d+)--", fragment)
            if target == self.theory and m and int(m.group(1)) in self.book_chapters:
                anchor = f"chapter-{int(m.group(1))}"
                return "xref:" + anchor, LinkRef(page, href, page, anchor)
            anchor = prefix + fragment if fragment else whole
            return "xref:" + anchor, LinkRef(page, href, page, anchor)
        joined = posixpath.join(posixpath.dirname(str(src)), path) + ("/" if path.endswith("/") else "")
        hit = self.site_routes.lookup(joined)
        if hit is not None:  # another page of the website: a source file or another course
            return "site:" + str(hit[0]), None
        return "missing:" + href, LinkRef(page, href, None, fragment)


def print_links(fragment: str, site: Site, course: Course, bib: Bibliography) -> str:
    """Replace the marked links: cross-references, citations or plain text."""

    def sub(m: re.Match) -> str:
        kind, target, inner = m.group(1), html.unescape(m.group(2)), m.group(3)
        if kind == "xref":
            return f'{inner}<span class="xref" data-ref="#{esc(target)}"></span>'
        if kind == "url":
            return f"{inner} {bib.cite(bib.add_online(strip_tags(inner).strip(), target))}"
        if kind == "site":
            cdir = target.split("/", 1)[0]
            other = next((c for c in site.courses if c.dir == cdir), None)
            if other is None:
                return inner
            url = site.config.absolute(str(other.index))
            if other is course:
                title = f"{course.title}: source code and website edition, {site.config.name}"
            else:
                title = f"{other.title}, a course at {site.config.name}"
            return f"{inner} {bib.cite(bib.add_online(title, url))}"
        if kind == "missing":
            return f'<span data-missing="{esc(target)}">{inner}</span>'
        return inner

    return _LINK.sub(sub, fragment)


def name_files(fragment: str) -> str:
    """'DOCUMENTATION.md' -> 'Appendix B', 'THEORY.md' -> 'this book', …"""
    fragment = re.sub(r"<code>((?:README|DOCUMENTATION|THEORY)\.md)</code>", r"\1", fragment)
    # The theory texts introduce themselves as a "companion" to the course
    # text; in the book they are the main text.
    fragment = re.sub(r"\bThis file is the <strong>companion</strong>", "This book is the main text", fragment)
    fragment = re.sub(r"\b([Tt])his companion\b", lambda m: m.group(1) + "his book", fragment)
    names = {f: v[2] for f, v in BOOK_FILES.items()}

    def fn(text: str) -> str:
        def sub(m: re.Match) -> str:
            word = names[m.group(0)]
            before = text[: m.start()].rstrip()
            if word.islower() and (not before or before.endswith((".", "!", "?", ":"))):
                word = word[0].upper() + word[1:]
            return word
        return re.sub(r"\b(?:README|DOCUMENTATION|THEORY)\.md\b", sub, text)

    return map_text(fragment, fn, frozenset({"pre"}))


# ---------------------------------------------------------------------------
# Divisions: introduction, chapters, appendices, bibliography
# ---------------------------------------------------------------------------

@dataclass
class Division:
    id: str
    label: str     # "Chapter 3", "Appendix B", or ""
    title: str
    body: str      # HTML after the title
    kind: str      # "intro" | "chapter" | "appendix" | "bibliography"

    def subheads(self) -> list[tuple[str, str, str]]:
        """Numbered sub chapters ("3.1 Title") as (id, number, title), for the contents."""
        out = []
        for hid, inner in re.findall(r'<h2 id="([^"]+)"[^>]*>(.*?)</h2>', self.body, re.S):
            m = re.match(r"(\d+\.\d+)\s+(.+)", " ".join(strip_tags(inner).split()))
            if m:
                out.append((hid, m.group(1), m.group(2)))
        return out

    def running_head(self) -> str:
        return f"{self.label} · {self.title}" if self.label else self.title

    def to_html(self) -> str:
        label = f'<span class="div-label">{esc(self.label)}</span>' if self.label else ""
        return (
            f'<section class="division {self.kind}">'
            f'<h1 id="{esc(self.id)}" data-running="{esc(self.running_head())}" '
            f'data-bookmark="{esc(self.running_head())}">{label}{esc(self.title)}</h1>\n'
            f"{self.body}</section>"
        )


def theory_divisions(theory_html: str) -> list[Division]:
    """Split the theory into an Introduction and its chapters.

    Each h2 of THEORY.md is a chapter ("1. Digital audio", "Chapter 1 — …").
    h2 sections before the first numbered chapter (overviews, a "0." primer)
    belong to the Introduction."""
    theory_html = re.sub(r"<h1[^>]*>.*?</h1>", "", theory_html, count=1, flags=re.S)
    chunks = re.split(r"(?=<h2 )", theory_html)
    intro, divisions, started = [chunks[0]], [], False
    for chunk in chunks[1:]:
        m = re.match(r'<h2 id="([^"]+)"[^>]*>(.*?)</h2>', chunk, re.S)
        hid, text = m.group(1), " ".join(strip_tags(m.group(2)).split())
        num = _CHAPTER.match(text)
        if num and int(num.group(1)) >= 1:
            started = True
        if not started:
            intro.append(_shift_headings(chunk, 0))  # stays h2: a section of the Introduction
            continue
        body = _shift_headings(chunk[m.end():], -1)  # chapter sections h3 -> h2
        if num and int(num.group(1)) >= 1:
            divisions.append(Division(hid, f"Chapter {num.group(1)}", num.group(2).strip(), body, "chapter"))
        else:
            divisions.append(Division(hid, "", text, body, "chapter"))
    intro_html = "".join(intro).strip()
    if strip_tags(intro_html).strip():
        divisions.insert(0, Division("introduction", "", "Introduction", intro_html, "intro"))
    return divisions


def book_division(n: int, anchor: str, chapter_html: str) -> Division:
    """One book chapter file -> a division. Its '# Chapter N — Title' becomes
    the division title; the old heading id stays as an anchor for links."""
    m = re.search(r'<h1 id="([^"]*)"[^>]*>(.*?)</h1>', chapter_html, re.S)
    title = " ".join(strip_tags(m.group(2)).split()) if m else f"Chapter {n}"
    body = chapter_html.replace(m.group(0), f'<span id="{m.group(1)}"></span>', 1) if m else chapter_html
    t = re.match(r"Chapter (\d+) — (.+)", title)
    if n == 0:
        return Division(anchor, "", title, body, "intro")
    return Division(anchor, f"Chapter {n}", t.group(2) if t else title, body, "chapter")


def appendix(anchor: str, letter: str, title: str, body_html: str) -> Division:
    body = re.sub(r"<h1[^>]*>.*?</h1>", "", body_html, count=1, flags=re.S)
    return Division(anchor, f"Appendix {letter}", title, body, "appendix")


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------

@dataclass
class Book:
    course: Course
    html: str
    problems: list[str]
    divisions: list[Division]
    bibliography: Bibliography


def book_chapters(site: Site, course: Course) -> list[Path]:
    """The course's book chapters (book/NN-*.md), if it has a book."""
    d = site.repo / course.dir / "book"
    return sorted(d.glob("[0-9][0-9]-*.md")) if d.is_dir() else []


def assemble(site: Site, course: Course, *, with_source: bool = False, paper: str = "a4") -> Book:
    """Build the print HTML for one course.

    With book/ chapters, they are the main text and THEORY.md contributes only
    its Further reading; without, THEORY.md's chapters are the main text."""
    chapters = book_chapters(site, course)
    files = dict(BOOK_FILES)
    for md in chapters:
        n = int(md.name[:2])
        files[f"book/{md.name}"] = (f"b{n}-", "introduction" if n == 0 else f"chapter-{n}",
                                    "the Introduction" if n == 0 else f"Chapter {n}")
    if chapters:
        first = files[f"book/{chapters[0].name}"][1]
        files["THEORY.md"] = ("", first, "this book")
    links = BookLinks(course.dir, site.routes, files)
    links.book_chapters = {int(md.name[:2]) for md in chapters if int(md.name[:2]) > 0}
    renderer = MarkdownRenderer(links, heading_anchors=False)
    page = PurePosixPath(course.dir, "book.html")
    rendered: dict[str, str] = {}
    for name, (prefix, _whole, _ref) in BOOK_FILES.items():
        path = site.repo / course.dir / name
        if path.is_file():
            r = renderer.render(path.read_text(encoding="utf-8"), PurePosixPath(course.dir, name), page, id_prefix=prefix)
            rendered[name] = _TOC_SECTION.sub("", r.html)  # the book has its own contents page

    bib = Bibliography()
    theory = rendered.get("THEORY.md", "")
    m = _FURTHER_READING.search(theory)
    if m:
        # With book chapters, THEORY.md is not printed and each chapter lists its
        # own reading; THEORY.md's list would only add second copies of those works.
        if not chapters:
            bib.load_further_reading(m.group(0))
        theory = theory[: m.start()] + theory[m.end():]

    def finish(fragment: str) -> str:
        return name_files(print_links(fragment, site, course, bib))

    if chapters:
        divisions = []
        for md in chapters:
            n = int(md.name[:2])
            prefix, anchor, _ = files[f"book/{md.name}"]
            r = renderer.render(md.read_text(encoding="utf-8"), PurePosixPath(course.dir, "book", md.name),
                                page, id_prefix=prefix)
            body = r.html
            fr = _FURTHER_READING.search(body)
            if fr:
                bib.load_further_reading(fr.group(0), default_group=f"Chapter {n}" if n else "Introduction")
                body = body[: fr.start()] + body[fr.end():]
            divisions.append(book_division(n, anchor, finish(body)))
    else:
        divisions = theory_divisions(finish(theory))
    if "README.md" in rendered:
        divisions.append(appendix("appendix-a", "A", "Running the course", finish(rendered["README.md"])))
    if "DOCUMENTATION.md" in rendered:
        divisions.append(appendix("appendix-b", "B", "Code reference", finish(rendered["DOCUMENTATION.md"])))
    if with_source and course.sources:
        divisions.append(_source_appendix(course))
    for d in divisions:
        d.body = bib.autocite(d.body)
    if bib.entries:
        divisions.append(Division("bibliography", "", "Bibliography", bib.to_html(), "bibliography"))

    body_html = "".join(d.to_html() for d in divisions)
    ids = set(re.findall(r'\sid="([^"]+)"', body_html))
    # Judged on the final document: links in removed sections (the documents'
    # own tables of contents) do not count.
    problems = [f"{html.unescape(h)!r}: no such file" for h in re.findall(r'data-missing="([^"]*)"', body_html)]
    problems += [f"cross-reference to missing anchor #{html.unescape(a)}"
                 for a in re.findall(r'class="xref" data-ref="#([^"]*)"', body_html) if html.unescape(a) not in ids]
    if "<a " in body_html:
        problems.append("a hyperlink survived into the print HTML")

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
<body data-course="{esc(course.title)}">
{_cover(site, course)}
{_contents(divisions)}
{body_html}
</body>
</html>
"""
    return Book(course, doc, problems, divisions, bib)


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
    return (
        '<section class="cover">'
        f'<p class="cover-site">{esc(site.config.name)}</p>'
        f'<p class="cover-title">{esc(course.title)}</p>'
        f'<p class="cover-summary">{esc(course.summary)}</p>'
        f'<p class="cover-meta">{esc(course.cfg.lang)} · {course.chapters} chapters · {esc(course.cfg.track)}</p>'
        f'<p class="cover-url">{esc(site.config.absolute(str(course.index)))}</p>'
        f'<p class="cover-date">{date.today():%B %Y}</p>'
        "</section>"
    )


def _contents(divisions: list[Division]) -> str:
    rows = []
    for d in divisions:
        num = d.label.split()[-1] if d.label else ""
        cls = "toc-appendix" if d.kind == "appendix" else ("toc-chapter" if num else "toc-plain")
        rows.append(
            f'<li class="{cls}"><span class="toc-num">{esc(num)}</span>'
            f'<span class="toc-entry" data-ref="#{esc(d.id)}">{esc(d.title)}</span></li>'
        )
        if d.kind == "chapter":
            rows += [
                f'<li class="toc-sub"><span class="toc-num">{esc(k)}</span>'
                f'<span class="toc-entry" data-ref="#{esc(hid)}">{esc(t)}</span></li>'
                for hid, k, t in d.subheads()
            ]
    return f'<section class="contents"><p class="contents-title">Contents</p><ol>{"".join(rows)}</ol></section>'


def _source_appendix(course: Course) -> Division:
    files = []
    for sp in course.sources:
        text = sp.src.read_text(encoding="utf-8", errors="replace")
        if sp.src.suffix == ".ipynb":  # print a notebook as a percent-format script
            code, n = highlight_file(notebook_mod.to_script(text), sp.src.stem + ".py")
        else:
            code, n = highlight_file(text, sp.src.name)
        # Print has no use for the per-line links; keep the numbers as text.
        code = re.sub(r'<a href="#L\d+" aria-hidden="true" tabindex="-1">(\d+)</a>', r'<span class="lnum">\1</span>', code)
        code = re.sub(r'<span class="ln" id="L\d+">', '<span class="ln">', code)
        files.append(f'<h2 class="src-file">{esc(str(sp.path_in_course))} <span class="src-lines">{n} lines</span></h2>{code}')
    return Division("appendix-c", "Appendix C", "Source files", "".join(files), "appendix")
