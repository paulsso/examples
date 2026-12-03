"""The page model. Every page on the site is a `Page`; the shell (templates.py)
only relies on the interface below, so adding a new kind of page means one
new subclass and nothing else."""

from __future__ import annotations

import html
import re
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath
from typing import TYPE_CHECKING

from .config import CourseConfig
from .highlight import highlight_file, lexer_label
from .markdown import Heading, MarkdownRenderer, Section
from . import notebook
from .routes import LinkRef, rel_href

if TYPE_CHECKING:  # pragma: no cover
    from .build import Site

WORDS_PER_MINUTE = 230


def esc(s: str) -> str:
    return html.escape(s, quote=True)


@dataclass
class Course:
    cfg: CourseConfig
    title: str = ""
    summary: str = ""
    chapters: int = 0
    pages: list["MarkdownPage"] = field(default_factory=list)   # overview, text, theory
    book: list["MarkdownPage"] = field(default_factory=list)    # book/NN-*.md chapters, if any
    sources: list["SourcePage"] = field(default_factory=list)

    @property
    def dir(self) -> str:
        return self.cfg.dir

    @property
    def index(self) -> PurePosixPath:
        return PurePosixPath(self.dir, "index.html")


class Page(ABC):
    """One HTML page. `prepare` renders content; the rest is read by the shell."""

    kind: str = "page"

    def __init__(self, out: PurePosixPath, course: Course | None = None):
        self.out = out
        self.course = course
        self.title = ""
        self.nav_title = ""
        self.description = ""
        self.headings: list[Heading] = []
        self.ids: set[str] = set()
        self.links: list[LinkRef] = []
        self.sections: list[Section] = []
        self.body = ""

    @abstractmethod
    def prepare(self, site: "Site") -> None:
        """Render this page's content (body, title, headings, links, sections)."""

    # Hooks the shell may use; sensible defaults.
    def meta_line(self) -> str:
        return ""

    def in_sitemap(self) -> bool:
        return True

    def toc(self) -> list[Heading]:
        """Headings for the 'On this page' rail (which makes a document's own
        'Table of Contents' heading redundant there)."""
        return [h for h in self.headings
                if h.level in (2, 3) and h.text.lower() not in ("table of contents", "contents")]


class MarkdownPage(Page):
    """A course README / DOCUMENTATION / THEORY, or the repository README."""

    def __init__(self, src: Path, src_rel: PurePosixPath, out: PurePosixPath,
                 course: Course | None, kind: str, nav_title: str):
        super().__init__(out, course)
        self.src = src
        self.src_rel = src_rel
        self.kind = kind
        self.nav_title = nav_title
        self.words = 0
        self.summary = ""

    def prepare(self, site: "Site") -> None:
        text = self.src.read_text(encoding="utf-8")
        r = site.renderer.render(text, self.src_rel, self.out)
        self.body, self.title, self.headings = r.html, r.title, r.headings
        self.ids, self.links, self.sections, self.summary = r.ids, r.links, r.sections, r.summary
        self.description = self.summary
        self.words = len(re.findall(r"\w+", text))
        if self.kind == "book":  # "Chapter 3 — ODE Integrators" -> "3. ODE Integrators"
            m = re.match(r"Chapter (\d+) — (.+)", self.title)
            self.nav_title = f"{m.group(1)}. {m.group(2)}" if m else self.title

    def meta_line(self) -> str:
        if self.kind not in ("text", "theory", "book"):
            return ""
        minutes = max(1, round(self.words / WORDS_PER_MINUTE))
        return f"{minutes} min read"


class SourcePage(Page):
    """A course source file, highlighted, with linkable line numbers."""

    kind = "source"

    def __init__(self, src: Path, src_rel: PurePosixPath, out: PurePosixPath, course: Course):
        super().__init__(out, course)
        self.src = src
        self.src_rel = src_rel
        self.path_in_course = PurePosixPath(*src_rel.parts[1:])
        self.nav_title = str(self.path_in_course)
        self.lines = 0
        self.language = ""

    def prepare(self, site: "Site") -> None:
        text = self.src.read_text(encoding="utf-8", errors="replace")
        code, self.lines = highlight_file(text, self.src.name)
        self.language = lexer_label(self.src.name, text)
        self.title = str(self.path_in_course)
        self.description = f"{self.title}: {self.language} source of the {self.course.cfg.short} course."
        repo = ""
        if site.config.repo_url:
            url = f"{site.config.repo_url}/blob/{site.config.repo_branch}/{self.src_rel}"
            repo = f' · <a class="ext" rel="noopener" href="{esc(url)}">view in repository</a>'
        self.body = (
            f'<h1 class="src-title"><span class="src-dir">{esc(self.course.dir)}/</span>{esc(self.title)}</h1>\n'
            f'<p class="page-meta">{esc(self.language)} · {self.lines} lines{repo}</p>\n'
            + code
        )
        self.sections = [Section(self.title, "", [f"{self.course.cfg.short} source file {self.language}"])]
        self.ids = {f"L{i}" for i in range(1, self.lines + 1)}

    def toc(self) -> list[Heading]:
        return []


class NotebookPage(SourcePage):
    """A Jupyter notebook: its Markdown cells as text, its code cells highlighted."""

    def prepare(self, site: "Site") -> None:
        text = self.src.read_text(encoding="utf-8")
        r = site.renderer.render(notebook.to_markdown(text), self.src_rel, self.out)
        n_cells = len(notebook.cells(text))
        self.language = "Jupyter notebook"
        self.title = r.title or str(self.path_in_course)
        self.headings, self.links, self.sections = r.headings, r.links, r.sections
        self.ids = set(r.ids)
        self.description = r.summary or f"{self.path_in_course}: notebook of the {self.course.cfg.short} course."
        repo = ""
        if site.config.repo_url:
            url = f"{site.config.repo_url}/blob/{site.config.repo_branch}/{self.src_rel}"
            repo = f' · <a class="ext" rel="noopener" href="{esc(url)}">view in repository</a>'
        self.body = (
            f'<p class="page-meta"><span class="src-dir">{esc(self.course.dir)}/</span>{esc(str(self.path_in_course))}'
            f' · {esc(self.language)} · {n_cells} cells{repo}</p>\n' + r.html
        )

    def toc(self) -> list[Heading]:
        return Page.toc(self)


class HomePage(Page):
    kind = "home"

    def __init__(self) -> None:
        super().__init__(PurePosixPath("index.html"))

    def prepare(self, site: "Site") -> None:
        cfg = site.config
        self.title = cfg.name
        self.description = cfg.tagline
        parts = [
            '<header class="hero">',
            f'<p class="eyebrow">{len(site.courses)} courses · theory · worked examples · tested</p>',
            f"<h1>{esc(cfg.name)}</h1>",
            f'<p class="lede">{esc(cfg.tagline)}</p>',
            "</header>",
            '<section class="layers" aria-label="How each course is built">',
            _layer("Overview", "What the course is, how it is laid out, and how to run it."),
            _layer("Course text", "Every chapter and every function, explained in order."),
            _layer("Theory", "Derivations, worked examples with real output, exercises with answers, and test sketches."),
            "</section>",
        ]
        for track in cfg.tracks:
            parts.append(f'<section class="track"><h2 id="{esc(_slug(track.title))}">{esc(track.title)}</h2>')
            parts.append(f'<p class="track-blurb">{esc(track.blurb)}</p><div class="cards">')
            for cc in track.courses:
                parts.append(_card(site.course(cc.dir), self.out))
            parts.append("</div></section>")
        parts.append(
            '<section class="colophon"><h2 id="about-this-site">About this site</h2>'
            "<p>Every course ships a self-checking examples program: each number quoted in a "
            "<em>Theory</em> page is reproduced by running it, and the build of this site fails "
            "on any broken link or anchor. Source files are rendered alongside the text so a "
            "reference like <code>main.c</code> is one click away.</p></section>"
        )
        self.body = "\n".join(parts)
        self.headings = [Heading(2, t.title, _slug(t.title)) for t in cfg.tracks]
        self.headings.append(Heading(2, "About this site", "about-this-site"))
        self.ids = {h.id for h in self.headings}
        self.sections = [Section(cfg.name, "", [cfg.tagline])]


class NotFoundPage(Page):
    kind = "404"

    def __init__(self) -> None:
        super().__init__(PurePosixPath("404.html"))

    def prepare(self, site: "Site") -> None:
        self.title = "Page not found"
        self.description = "This page does not exist."
        self.body = (
            '<header class="hero"><p class="eyebrow">404</p><h1>Page not found</h1>'
            '<p class="lede">That page does not exist. Try the search (press <kbd>/</kbd>) '
            f'or start from the <a href="{esc(site.config.base_path)}index.html">course catalogue</a>.</p></header>'
        )

    def in_sitemap(self) -> bool:
        return False

    def toc(self) -> list[Heading]:
        return []


# ---------------------------------------------------------------------------

def _slug(text: str) -> str:
    from .slug import github_slug
    return github_slug(text)


def _layer(name: str, text: str) -> str:
    return f'<div class="layer"><h3>{esc(name)}</h3><p>{esc(text)}</p></div>'


def _truncate(text: str, limit: int = 260) -> str:
    text = text.rstrip()
    if text.endswith(":"):  # a README paragraph that introduces a list
        text = text[:-1] + "."
    if len(text) <= limit:
        return text
    cut = text[:limit].rsplit(" ", 1)[0].rstrip(",;:—-")
    return cut + "…"


def _card(course: Course, from_page: PurePosixPath) -> str:
    targets = list(course.pages)
    if course.book:  # "Book" opens the first chapter, right after the overview
        targets.insert(1, _BookLink(course.book[0].out))
    links = " ".join(
        f'<a href="{esc(rel_href(p.out, from_page))}">{esc(p.nav_title)}</a>' for p in targets
    )
    return (
        '<article class="card">'
        f'<p class="card-meta">{esc(course.cfg.lang)} · {course.chapters} chapters</p>'
        f'<h3><a class="card-title" href="{esc(rel_href(course.index, from_page))}">{esc(course.title)}</a></h3>'
        f"<p>{esc(_truncate(course.summary))}</p>"
        f'<p class="card-links">{links}</p>'
        "</article>"
    )


@dataclass(frozen=True)
class _BookLink:
    out: PurePosixPath
    nav_title: str = "Book"
