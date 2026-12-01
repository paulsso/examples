"""The route table: where each repository file lands on the site, and how a
link written in the repository (relative to a Markdown file) becomes a link
on the site (relative to an HTML page)."""

from __future__ import annotations

import posixpath
import re
from dataclasses import dataclass, field
from pathlib import PurePosixPath
from typing import Protocol
from urllib.parse import unquote

_EXTERNAL = re.compile(r"^(?:[a-zA-Z][a-zA-Z0-9+.-]*:|//)")


def rel_href(target: PurePosixPath | str, from_page: PurePosixPath | str) -> str:
    """Relative URL from the page `from_page` to `target` (both site-root paths)."""
    from_dir = posixpath.dirname(str(from_page)) or "."
    return posixpath.relpath(str(target), from_dir)


@dataclass(frozen=True)
class LinkRef:
    """One internal link, recorded so the checker can verify it after rendering."""

    page: PurePosixPath          # page that contains the link (site path)
    original: str                # href as written in the source
    target: PurePosixPath | None # resolved site path; None if unresolved
    fragment: str                # '' if none


class LinkResolver(Protocol):
    """Turns an href written in a repository file into the href to emit.

    The website uses RouteTable (relative links between HTML pages); the PDF
    books use their own policy (in-document anchors, else absolute URLs)."""

    def resolve(self, href: str, src: PurePosixPath, page: PurePosixPath) -> tuple[str, LinkRef | None]: ...


@dataclass
class RouteTable:
    files: dict[PurePosixPath, PurePosixPath] = field(default_factory=dict)
    dirs: dict[PurePosixPath, tuple[PurePosixPath, str]] = field(default_factory=dict)

    def add_file(self, src: PurePosixPath | str, out: PurePosixPath | str) -> None:
        self.files[PurePosixPath(src)] = PurePosixPath(out)

    def add_dir(self, src: PurePosixPath | str, out: PurePosixPath | str, fragment: str = "") -> None:
        self.dirs[PurePosixPath(src)] = (PurePosixPath(out), fragment)

    def lookup(self, repo_path: str) -> tuple[PurePosixPath, str] | None:
        """Site path (+ default fragment) for a repository path, file or directory."""
        is_dir = repo_path.endswith("/") or repo_path in ("", ".")
        norm = PurePosixPath(posixpath.normpath(repo_path or "."))
        if not is_dir and norm in self.files:
            return self.files[norm], ""
        if norm in self.dirs:
            return self.dirs[norm]
        return None

    def resolve(self, href: str, src: PurePosixPath, page: PurePosixPath) -> tuple[str, LinkRef | None]:
        """Rewrite `href` (written in repo file `src`) for the site page `page`.

        Returns the href to emit and a LinkRef to check (None for external
        links, which are left untouched)."""
        if not href or _EXTERNAL.match(href):
            return href, None
        path, _, fragment = href.partition("#")
        fragment = unquote(fragment)  # markdown-it percent-encodes non-ASCII
        path = path.split("?", 1)[0]
        if not path:  # same-page anchor
            return href, LinkRef(page, href, page, fragment)
        joined = posixpath.join(posixpath.dirname(str(src)), path)
        if path.endswith("/"):
            joined += "/"
        hit = self.lookup(joined)
        if hit is None:
            return href, LinkRef(page, href, None, fragment)
        target, default_fragment = hit
        fragment = fragment or default_fragment
        out = rel_href(target, page) + (f"#{fragment}" if fragment else "")
        return out, LinkRef(page, href, target, fragment)
