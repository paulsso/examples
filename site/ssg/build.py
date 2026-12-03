"""Orchestration: discover -> route -> render -> check -> write."""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from xml.sax.saxutils import escape as xml_escape

from .config import SiteConfig
from .highlight import pygments_css
from .markdown import MarkdownRenderer
from .pages import Course, HomePage, MarkdownPage, NotebookPage, NotFoundPage, Page, SourcePage
from .routes import RouteTable
from .templates import render_page

ASSETS = Path(__file__).resolve().parent.parent / "assets"
MARKER = ".ssg-output"  # marks a directory this generator owns (safe to clear)

# (file in course dir, output name, page kind, label in navigation)
COURSE_DOCS = (
    ("README.md", "index.html", "overview", "Overview"),
    ("DOCUMENTATION.md", "documentation.html", "text", "Course text"),
    ("THEORY.md", "theory.html", "theory", "Theory"),
)
SKIP_SOURCE = re.compile(r"(^|/)(\.[^/]*|out/.*|target/.*|__pycache__/.*)$|\.md$")
SEARCH_TEXT_LIMIT = 4000
_CHAPTER = re.compile(r"^(?:Chapter\s+)?(\d+)\b")


class BuildError(Exception):
    pass


@dataclass(frozen=True)
class LinkProblem:
    page: str
    href: str
    reason: str

    def __str__(self) -> str:
        return f"{self.page}: {self.href!r} — {self.reason}"


class Site:
    def __init__(self, repo: Path, config: SiteConfig):
        self.repo = repo
        self.config = config
        self.routes = RouteTable()
        self.renderer = MarkdownRenderer(self.routes)
        self.courses: list[Course] = []
        self.pages: list[Page] = []
        self.asset_version = _assets_hash()
        self._by_dir: dict[str, Course] = {}

    # -- discovery ----------------------------------------------------------
    def discover(self) -> None:
        self.routes.add_file("README.md", "index.html")
        self.routes.add_dir(".", "index.html")
        for cc in self.config.courses:
            cdir = self.repo / cc.dir
            if not (cdir / "README.md").is_file():
                raise BuildError(f"course {cc.dir!r} in site.toml has no README.md")
            course = Course(cc)
            self.courses.append(course)
            self._by_dir[cc.dir] = course
            self.routes.add_dir(cc.dir, course.index)
            for name, out, kind, label in COURSE_DOCS:
                if (cdir / name).is_file():
                    src_rel = PurePosixPath(cc.dir, name)
                    page = MarkdownPage(cdir / name, src_rel, PurePosixPath(cc.dir, out), course, kind, label)
                    course.pages.append(page)
                    self.routes.add_file(src_rel, page.out)
            book_dir = cdir / "book"
            for md in sorted(book_dir.glob("[0-9][0-9]-*.md")) if book_dir.is_dir() else []:
                src_rel = PurePosixPath(cc.dir, "book", md.name)
                page = MarkdownPage(md, src_rel, PurePosixPath(cc.dir, "book", md.stem + ".html"),
                                    course, "book", "Introduction" if md.name.startswith("00") else md.stem)
                course.book.append(page)
                self.routes.add_file(src_rel, page.out)
            if course.book:
                self.routes.add_dir(PurePosixPath(cc.dir, "book"), course.book[0].out)
            for rel in self._source_files(cc.dir):
                src_rel = PurePosixPath(rel)
                out = PurePosixPath(cc.dir, "code", *src_rel.parts[1:]).with_name(src_rel.name + ".html")
                page_cls = NotebookPage if src_rel.suffix == ".ipynb" else SourcePage
                sp = page_cls(self.repo / rel, src_rel, out, course)
                course.sources.append(sp)
                self.routes.add_file(src_rel, out)
                for parent in list(src_rel.parents)[:-2]:  # sub-directories inside the course
                    if parent not in self.routes.dirs:
                        self.routes.add_dir(parent, course.index, "source-files")
        self.pages = [HomePage()]
        for c in self.courses:
            self.pages += c.pages + c.book + c.sources
        self.pages.append(NotFoundPage())

    def _source_files(self, course_dir: str) -> list[str]:
        try:
            out = subprocess.run(
                ["git", "ls-files", "-z", "--", course_dir], cwd=self.repo,
                capture_output=True, check=True,
            ).stdout.decode().split("\0")
            files = [f for f in out if f]
        except (OSError, subprocess.CalledProcessError):  # not a git checkout
            base = self.repo / course_dir
            files = [str(p.relative_to(self.repo)) for p in base.rglob("*") if p.is_file()]
        keep = [f for f in files if not SKIP_SOURCE.search(f) and _is_text(self.repo / f)]
        return sorted(keep, key=lambda f: (f.count("/") > 1, f.lower()))

    # -- queries used by templates --------------------------------------------
    def course(self, cdir: str) -> Course:
        return self._by_dir[cdir]

    def reading_order(self) -> list[Page]:
        """Overview, then the book's chapters (if any), then course text and theory."""
        return [p for c in self.courses for p in c.pages[:1] + c.book + c.pages[1:]]

    def neighbours(self, page: Page) -> tuple[Page | None, Page | None]:
        if isinstance(page, SourcePage):
            seq: list[Page] = page.course.sources
        elif page.kind == "home":
            order = self.reading_order()
            return None, (order[0] if order else None)
        else:
            seq = self.reading_order()
        if page not in seq:
            return None, None
        i = seq.index(page)
        return (seq[i - 1] if i > 0 else None), (seq[i + 1] if i + 1 < len(seq) else None)

    # -- rendering ------------------------------------------------------------
    def prepare(self) -> None:
        for course in self.courses:  # course pages first: the home page reads their summaries
            for page in course.pages + course.book + course.sources:
                page.prepare(self)
            overview = course.pages[0]
            _append_source_listing(overview, course)
            course.title = overview.title
            course.summary = overview.summary
            course.chapters = max(
                (int(m.group(1)) for p in course.pages for h in p.headings
                 if h.level == 2 and (m := _CHAPTER.match(h.text))),
                default=0,
            )
        for page in self.pages:
            if page.course is None:
                page.prepare(self)

    def check_links(self) -> list[LinkProblem]:
        by_out = {p.out: p for p in self.pages}
        problems: list[LinkProblem] = []
        for page in self.pages:
            for ref in page.links:
                if ref.target is None:
                    problems.append(LinkProblem(str(page.out), ref.original, "no such file on the site"))
                    continue
                target = by_out.get(ref.target)
                if target is None:
                    problems.append(LinkProblem(str(page.out), ref.original, f"route to missing page {ref.target}"))
                elif ref.fragment and ref.fragment not in target.ids:
                    problems.append(LinkProblem(str(page.out), ref.original, f"no anchor #{ref.fragment} in {ref.target}"))
        return problems

    # -- output ---------------------------------------------------------------
    def write(self, out: Path) -> None:
        _prepare_out_dir(out)
        for page in self.pages:
            dest = out / page.out
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(render_page(self, page), encoding="utf-8")
        assets = out / "assets"
        shutil.copytree(ASSETS, assets, dirs_exist_ok=True)
        (assets / "style.css").write_text(
            (ASSETS / "style.css").read_text(encoding="utf-8") + "\n" + pygments_css(), encoding="utf-8"
        )
        (assets / "search-index.js").write_text(
            "window.SEARCH_INDEX=" + json.dumps(self.search_index(), ensure_ascii=False, separators=(",", ":")) + ";\n",
            encoding="utf-8",
        )
        (out / "sitemap.xml").write_text(self.sitemap(), encoding="utf-8")
        (out / "robots.txt").write_text(
            f"User-agent: *\nAllow: /\nSitemap: {self.config.absolute('sitemap.xml')}\n", encoding="utf-8"
        )
        (out / ".nojekyll").write_text("", encoding="utf-8")
        (out / MARKER).write_text("Generated by site/build.py; safe to delete.\n", encoding="utf-8")

    def search_index(self) -> list[dict[str, str]]:
        entries = []
        for page in self.pages:
            if page.kind == "404":
                continue
            course = page.course.cfg.short if page.course else ""
            for s in page.sections:
                text = " ".join(" ".join(s.text).split())
                entries.append({
                    "t": s.title,
                    "p": page.nav_title or page.title,
                    "c": course,
                    "u": str(page.out) + (f"#{s.anchor}" if s.anchor else ""),
                    "x": text[:SEARCH_TEXT_LIMIT],
                })
        return entries

    def sitemap(self) -> str:
        urls = "".join(
            f"  <url><loc>{xml_escape(self.config.absolute(str(p.out)))}</loc></url>\n"
            for p in self.pages if p.in_sitemap()
        )
        return ('<?xml version="1.0" encoding="UTF-8"?>\n'
                '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n' + urls + "</urlset>\n")


def build(repo: Path, config: SiteConfig, out: Path, *, strict: bool = True) -> Site:
    site = Site(repo, config)
    site.discover()
    site.prepare()
    problems = site.check_links()
    if problems and strict:
        raise BuildError("broken links:\n  " + "\n  ".join(map(str, problems)))
    site.write(out)
    site.problems = problems  # type: ignore[attr-defined]
    return site


# ---------------------------------------------------------------------------

def _append_source_listing(overview: MarkdownPage, course: Course) -> None:
    """Add a 'Source files' section (target of links like `circuits/`)."""
    from html import escape
    from .markdown import Heading
    from .routes import rel_href

    if not course.sources or "source-files" in overview.ids:
        return
    rows = "".join(
        f'<li><a class="mono" href="{escape(rel_href(s.out, overview.out))}">{escape(s.nav_title)}</a></li>'
        for s in course.sources
    )
    overview.body += (
        '\n<h2 id="source-files">Source files<a class="anchor" href="#source-files" '
        'aria-label="Link to this section">#</a></h2>\n'
        f'<p>Every file of the course, highlighted, with linkable line numbers.</p>\n<ul class="file-list">{rows}</ul>\n'
    )
    overview.headings.append(Heading(2, "Source files", "source-files"))
    overview.ids.add("source-files")


def _is_text(path: Path) -> bool:
    try:
        chunk = path.read_bytes()[:8192]
    except OSError:
        return False
    if b"\0" in chunk:
        return False
    try:
        chunk.decode("utf-8")
    except UnicodeDecodeError as e:  # a multi-byte char cut at the 8 KiB boundary is fine
        return e.start >= len(chunk) - 4
    return True


def _assets_hash() -> str:
    h = hashlib.sha256()
    for p in sorted(ASSETS.rglob("*")):
        if p.is_file():
            h.update(p.read_bytes())
    h.update(pygments_css().encode())
    return h.hexdigest()[:10]


def _prepare_out_dir(out: Path) -> None:
    if out.exists():
        if any(out.iterdir()) and not (out / MARKER).exists():
            raise BuildError(f"refusing to overwrite {out}: not empty and not a previous site build")
        shutil.rmtree(out)
    out.mkdir(parents=True)
