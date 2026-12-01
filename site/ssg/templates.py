"""The page shell: head, top bar, course navigation, contents rail, pager."""

from __future__ import annotations

from pathlib import PurePosixPath
from typing import TYPE_CHECKING

from .pages import Course, Page, SourcePage, esc
from .routes import rel_href

if TYPE_CHECKING:  # pragma: no cover
    from .build import Site

ICON_MENU = '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M4 7h16M4 12h16M4 17h16"/></svg>'
ICON_SEARCH = '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="11" cy="11" r="6.5"/><path d="m16 16 4.5 4.5"/></svg>'
ICON_THEME = (
    '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="8"/>'
    '<path d="M12 4a8 8 0 0 1 0 16z" class="fill"/></svg>'
)

# Runs before first paint so a stored theme choice never flashes.
THEME_BOOT = (
    "<script>try{var t=localStorage.getItem('theme');"
    "if(t==='light'||t==='dark')document.documentElement.dataset.theme=t}catch(e){}</script>"
)


def render_page(site: "Site", page: Page) -> str:
    root = _root(site, page)
    title = page.title if page.kind == "home" else f"{page.title} · {site.config.name}"
    canonical = site.config.absolute(str(page.out))
    asset = lambda name: f"{root}assets/{name}?v={site.asset_version}"  # noqa: E731
    head = f"""<!doctype html>
<html lang="en" data-root="{esc(root)}">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)}</title>
<meta name="description" content="{esc(page.description[:300])}">
<link rel="canonical" href="{esc(canonical)}">
<meta property="og:type" content="article">
<meta property="og:site_name" content="{esc(site.config.name)}">
<meta property="og:title" content="{esc(page.title)}">
<meta property="og:description" content="{esc(page.description[:300])}">
<meta property="og:url" content="{esc(canonical)}">
<meta name="color-scheme" content="light dark">
<meta name="theme-color" content="#fbfaf6" media="(prefers-color-scheme: light)">
<meta name="theme-color" content="#14161a" media="(prefers-color-scheme: dark)">
{THEME_BOOT}
<link rel="stylesheet" href="{asset('fonts.css')}">
<link rel="stylesheet" href="{asset('style.css')}">
<link rel="icon" href="{root}assets/favicon.svg" type="image/svg+xml">
<script defer src="{asset('app.js')}"></script>
</head>"""
    return "\n".join([
        head,
        f'<body class="kind-{page.kind}">',
        '<a class="skip" href="#main">Skip to content</a>',
        _topbar(site, page, root),
        '<div class="shell">',
        _sidebar(site, page),
        '<main id="main" class="main">',
        _article(site, page),
        _pager(site, page),
        _footer(site, page),
        "</main>",
        _rail(page),
        "</div>",
        _search_dialog(),
        "</body>\n</html>\n",
    ])


# ---------------------------------------------------------------------------

def _root(site: "Site", page: Page) -> str:
    if page.kind == "404":  # served at arbitrary paths: anchor to the site root
        return site.config.base_path
    depth = len(page.out.parts) - 1
    return "../" * depth


def _link(site: "Site", page: Page, target: PurePosixPath, label: str, cls: str = "") -> str:
    """Link from `page` to the site path `target`; relative everywhere except
    the 404 page, which is served at arbitrary URLs and so links from the root."""
    if page.kind == "404":
        href = site.config.base_path + str(target)
    else:
        href = rel_href(target, page.out)
    attrs = f' class="{cls}"' if cls else ""
    if target == page.out:
        attrs += ' aria-current="page"'
    return f'<a{attrs} href="{esc(href)}">{esc(label)}</a>'


def _topbar(site: "Site", page: Page, root: str) -> str:
    crumbs = ""
    if page.course is not None:
        crumbs = (
            '<nav class="crumbs" aria-label="Breadcrumb">'
            + _link(site, page, page.course.index, page.course.cfg.short)
            + (f'<span aria-hidden="true">/</span><span>{esc(page.nav_title)}</span>' if page.out != page.course.index else "")
            + "</nav>"
        )
    return f"""<header class="topbar">
<button class="icon-btn nav-toggle" aria-controls="sidebar" aria-expanded="false" aria-label="Courses menu">{ICON_MENU}</button>
<a class="brand" href="{esc(root)}index.html">{esc(site.config.name)}</a>
{crumbs}
<span class="spacer"></span>
<button class="search-btn" aria-label="Search all courses" aria-keyshortcuts="/ Control+K">{ICON_SEARCH}<span>Search</span><kbd>/</kbd></button>
<button class="icon-btn theme-btn" aria-label="Colour theme: automatic" title="Colour theme">{ICON_THEME}</button>
</header>"""


def _sidebar(site: "Site", page: Page) -> str:
    out = ['<nav id="sidebar" class="sidebar" aria-label="Courses">']
    out.append('<div class="side-home">' + _link(site, page, PurePosixPath("index.html"), "All courses") + "</div>")
    for track in site.config.tracks:
        out.append(f'<p class="side-track">{esc(track.title)}</p><ul class="side-courses">')
        for cc in track.courses:
            course = site.course(cc.dir)
            is_current = page.course is course
            out.append(f'<li class="{"open" if is_current else ""}">')
            out.append(_link(site, page, course.index, cc.short, "side-course"))
            if is_current:
                out.append(_course_menu(site, page, course))
            out.append("</li>")
        out.append("</ul>")
    out.append("</nav>")
    return "\n".join(out)


def _course_menu(site: "Site", page: Page, course: Course) -> str:
    items = [f"<li>{_link(site, page, p.out, p.nav_title)}</li>" for p in course.pages]
    if course.book:
        chapters = "".join(f"<li>{_link(site, page, b.out, b.nav_title)}</li>" for b in course.book)
        open_book = " open" if page in course.book else ""
        items.insert(1, f'<li><details class="side-src side-book"{open_book}><summary>Book '
                        f'<span class="count">{len(course.book)}</span></summary><ul>{chapters}</ul></details></li>')
    files = "".join(f"<li>{_link(site, page, s.out, s.nav_title, 'mono')}</li>" for s in course.sources)
    open_attr = " open" if isinstance(page, SourcePage) else ""
    items.append(
        f'<li><details class="side-src"{open_attr}><summary>Source files '
        f'<span class="count">{len(course.sources)}</span></summary><ul>{files}</ul></details></li>'
    )
    return '<ul class="side-pages">' + "".join(items) + "</ul>"


def _toc_list(page: Page) -> str:
    toc = page.toc()
    if len(toc) < 2:
        return ""
    out, open_h2 = ["<ul>"], False
    for h in toc:
        if h.level == 2:
            if open_h2:
                out.append("</ul></li>")
            out.append(f'<li><a href="#{esc(h.id)}">{esc(h.text)}</a><ul>')
            open_h2 = True
        elif open_h2:
            out.append(f'<li><a href="#{esc(h.id)}">{esc(h.text)}</a></li>')
        else:
            out.append(f'<li><a href="#{esc(h.id)}">{esc(h.text)}</a></li>')
    if open_h2:
        out.append("</ul></li>")
    out.append("</ul>")
    return "".join(out)


def _rail(page: Page) -> str:
    toc = _toc_list(page)
    if not toc:
        return '<aside class="rail" aria-hidden="true"></aside>'
    return f'<aside class="rail"><nav class="toc" aria-label="On this page"><p class="toc-title">On this page</p>{toc}</nav></aside>'


def _article(site: "Site", page: Page) -> str:
    meta = ""
    if page.course is not None and page.kind in ("overview", "text", "theory", "book"):
        bits = [esc(page.course.cfg.lang), f"{page.course.chapters} chapters"]
        if page.meta_line():
            bits.append(esc(page.meta_line()))
        kicker = "Book" if page.kind == "book" else page.nav_title
        meta = f'<p class="page-kicker"><span>{esc(kicker)}</span> · {" · ".join(bits)}</p>'
    toc = _toc_list(page)
    inline_toc = (
        f'<details class="toc-inline"><summary>On this page</summary><nav class="toc" aria-label="On this page (compact)">{toc}</nav></details>'
        if toc else ""
    )
    return f'<article class="prose kind-{page.kind}">{meta}{inline_toc}\n{page.body}\n</article>'


def _pager(site: "Site", page: Page) -> str:
    prev, nxt = site.neighbours(page)
    if prev is None and nxt is None:
        return ""
    def cell(p: Page | None, rel: str, label: str) -> str:
        if p is None:
            return '<span class="pager-gap"></span>'
        course = f'{esc(p.course.cfg.short)} · ' if p.course is not None and p.course is not page.course else ""
        return (
            f'<a class="pager-{rel}" rel="{rel}" href="{esc(rel_href(p.out, page.out))}">'
            f'<span class="pager-label">{label}</span><span class="pager-title">{course}{esc(p.nav_title)}</span></a>'
        )
    return f'<nav class="pager" aria-label="Previous and next">{cell(prev, "prev", "Previous")}{cell(nxt, "next", "Next")}</nav>'


def _footer(site: "Site", page: Page) -> str:
    src = ""
    if site.config.repo_url and hasattr(page, "src_rel") and page.kind != "source":
        url = f"{site.config.repo_url}/blob/{site.config.repo_branch}/{page.src_rel}"
        src = f' · <a class="ext" rel="noopener" href="{esc(url)}">Markdown source</a>'
    return f'<footer class="foot"><p>{esc(site.config.name)}{src}</p></footer>'


def _search_dialog() -> str:
    return """<div class="search-overlay" hidden>
<div class="search-box" role="dialog" aria-modal="true" aria-label="Search all courses">
<div class="search-field">""" + ICON_SEARCH + """<input type="search" placeholder="Search all courses…" aria-label="Search all courses" autocomplete="off" spellcheck="false" aria-controls="search-results"><kbd class="search-esc">Esc</kbd></div>
<ol id="search-results" class="search-results" role="listbox" aria-label="Results"></ol>
<p class="search-hint"><kbd>↑</kbd><kbd>↓</kbd> move · <kbd>Enter</kbd> open · <kbd>Esc</kbd> close</p>
</div>
</div>"""
