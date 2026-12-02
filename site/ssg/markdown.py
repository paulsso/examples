"""Markdown -> HTML for course text: GitHub-compatible anchors, rewritten
links, Pygments highlighting, typeset super/subscripts in prose, and the
data the page shell needs (headings for the contents rail, plain-text
sections for search)."""

from __future__ import annotations

import html
import re
from dataclasses import dataclass, field
from pathlib import PurePosixPath
from typing import Callable

from markdown_it import MarkdownIt
from markdown_it.token import Token

from .highlight import highlight_block
from .routes import LinkRef, LinkResolver
from .slug import Slugger


@dataclass(frozen=True)
class Heading:
    level: int
    text: str
    id: str


@dataclass
class Section:
    """A searchable chunk: everything under one heading, as plain text."""

    title: str
    anchor: str
    text: list[str] = field(default_factory=list)


@dataclass
class RenderedMarkdown:
    html: str
    title: str
    headings: list[Heading]
    ids: set[str]
    links: list[LinkRef]
    sections: list[Section]
    summary: str


# ----------------------------------------------------------------------------
# Prose typesetting
# ----------------------------------------------------------------------------

# x^{…} / x_{…}  -> <sup>/<sub>; and the bare forms 2^k, n^2, 10^-3.
_SUP_BRACED = re.compile(r"(?<=[\w)\]}′'])\^\{([^{}]{1,40})\}")  # also after "_{n=1}"
_SUB_BRACED = re.compile(r"(?<=[\w)\]])_\{([^{}]{1,40})\}")
_SUP_BARE = re.compile(r"(?<=[\w)′])\^([−-]?\w{1,8})")


# Inside math only: x_n, max_j (a single-character subscript).
_SUB_BARE = re.compile(r"(?<=[\w)\]])_(\w)(?!\w)")


def typeset_prose(escaped: str) -> str:
    """Apply super/subscript markup to already HTML-escaped prose text."""
    escaped = _SUP_BRACED.sub(r"<sup>\1</sup>", escaped)
    escaped = _SUB_BRACED.sub(r"<sub>\1</sub>", escaped)
    return _SUP_BARE.sub(r"<sup>\1</sup>", escaped)


def typeset_math(escaped: str) -> str:
    """typeset_prose plus single-character subscripts (`J_n` -> J<sub>n</sub>)."""
    return _SUB_BARE.sub(r"<sub>\1</sub>", typeset_prose(escaped))


# Indented (unfenced) blocks in these texts are mostly displayed equations.
# Treat them as code only when they clearly look like code. (A line ending in
# '}' is not enough: 'ε^{2/3}' ends in one.)
_CODE_HINTS = re.compile(
    r"(;\s*$|[)\s]\{\s*$|^\s*\}\s*$|^\s*#include|//|^\s*(def|fn|let|return|for|while|if|class|struct|import)\b|=>|::|\(\)\s*\{)",
    re.M,
)


def looks_like_code(block: str) -> bool:
    return bool(_CODE_HINTS.search(block))


# Inline code that is really mathematics: it carries math symbols and none of
# the marks of a programming language. Rendered as typeset math, not code.
_MATH_CHARS = re.compile(
    r"[Ͱ-Ͽ⁰-₟∀-⋿←-⇿℀-⅏⌈-⌋⟨⟩·×÷±≈≤≥≠∞√∑∏∫∂′″²³¹½ħ‖]"
)
_CODE_MARKS = re.compile(r"::|==|!=|&&|\|\||&|>>|<<|0x[0-9A-Fa-f]|\w\(\)|;|\"|\[\w+\]\[|->|=>|\b[a-z]+_[a-z]{2,}")
_VARIABLE = re.compile(r"^[A-Za-z](?:′|')?$")


# ASCII-only formulas: f(t), x(t + T/2) = -x(t), O(n log n), 2^k. Every word
# must be one or two letters or a standard function name; there must be an
# operator or parenthesis; and nothing that only code has (++, a[i], calls()).
_ASCII_MATH = re.compile(r"^[A-Za-z0-9 ()+\-*/=<>.,^|!'{}]+$")
_ASCII_WORD = re.compile(r"[A-Za-z]+")
_MATH_FUNCS = {"sin", "cos", "tan", "tanh", "sinh", "cosh", "exp", "log", "ln", "lg",
               "max", "min", "sqrt", "mod", "abs", "det", "sgn", "arg", "atan"}


def _ascii_math(content: str) -> bool:
    if not _ASCII_MATH.match(content) or "++" in content or "--" in content or "()" in content:
        return False
    # '*' and compound operators are code's multiplication/assignment; '-O2'
    # is a flag; 'a32', 'i8', 'u32' are identifiers or types; 'as' is a cast.
    if re.search(r"\*|[<>!+\-/*|]=|(^|\s)-[A-Za-z][A-Za-z0-9]*(\s|$)|\b[A-Za-z]+\d+\b|\b\d+[uUlL]+\b|\b(as|if)\b", content):
        return False
    if not re.search(r"[()+\-*/=<>^|]", content) or not re.search(r"[A-Za-z]", content):
        return False
    words = _ASCII_WORD.findall(content)
    return all(len(w) <= 2 or w in _MATH_FUNCS for w in words) and not re.search(r"\d\.\d+\.\d", content)


def inline_code_kind(content: str) -> str:
    """'var' (a single-letter variable), 'math', or 'code'."""
    if _VARIABLE.match(content):
        return "var"
    if _MATH_CHARS.search(content) and not _CODE_MARKS.search(content):
        return "math"
    if _ascii_math(content) and not _CODE_MARKS.search(content):
        return "math"
    return "code"


def _plain(tokens: list[Token] | None) -> str:
    """Plain text of an inline token's children (what a heading 'says')."""
    out: list[str] = []
    for t in tokens or []:
        if t.type in ("text", "code_inline"):
            out.append(t.content)
        elif t.type in ("softbreak", "hardbreak"):
            out.append(" ")
        elif t.children:
            out.append(_plain(t.children))
    return "".join(out)


_TAG = re.compile(r"<[^>]+>")


def strip_tags(fragment: str) -> str:
    return html.unescape(_TAG.sub("", fragment))


# ----------------------------------------------------------------------------
# Renderer
# ----------------------------------------------------------------------------


class MarkdownRenderer:
    """Renders one Markdown file at a time against a shared route table."""

    def __init__(self, routes: LinkResolver, *, heading_anchors: bool = True):
        self.routes = routes
        self.heading_anchors = heading_anchors  # the "#" permalink after h2–h4 (off for print)
        md = MarkdownIt("commonmark", {"html": True, "typographer": False})
        md.enable(["table", "strikethrough"])
        md.core.ruler.push("heading_ids", self._heading_ids)
        def r(name: str, fn: Callable[..., str]) -> None:
            # markdown-it binds plain functions to its renderer (an extra first
            # argument); adapt every rule to (tokens, idx, options, env).
            md.add_render_rule(name, lambda _renderer, tokens, idx, options, env: fn(tokens, idx, options, env))

        r("text", self._text)
        r("code_inline", self._code_inline)
        r("fence", self._fence)
        r("code_block", self._code_block)
        r("link_open", self._link_open)
        r("heading_close", self._heading_close)
        r("table_open", lambda *a: '<div class="table-wrap"><table>\n')
        r("table_close", lambda *a: "</table></div>\n")
        self.md = md

    # -- core rule ----------------------------------------------------------
    @staticmethod
    def _heading_ids(state) -> None:
        slugger: Slugger = state.env.setdefault("slugger", Slugger())
        toks = state.tokens
        for i, tok in enumerate(toks):
            if tok.type == "heading_open":
                text = _plain(toks[i + 1].children).strip()
                hid = state.env.get("id_prefix", "") + slugger.slug(text)
                tok.attrSet("id", hid)
                toks[i + 2].meta["id"] = hid  # heading_close
                state.env["headings"].append(Heading(int(tok.tag[1]), text, hid))

    # -- render rules ---------------------------------------------------------
    @staticmethod
    def _text(tokens, idx, options, env) -> str:
        return typeset_prose(html.escape(tokens[idx].content, quote=False))

    @staticmethod
    def _code_inline(tokens, idx, options, env) -> str:
        content = tokens[idx].content
        escaped = html.escape(content, quote=False)
        kind = inline_code_kind(content)
        if kind == "var":
            return f'<var class="m">{escaped}</var>'
        if kind == "math":
            return f'<span class="m">{typeset_math(escaped)}</span>'
        return f"<code>{escaped}</code>"

    @staticmethod
    def _fence(tokens, idx, options, env) -> str:
        tok = tokens[idx]
        lang = (tok.info or "").strip().split()[0] if tok.info else ""
        return highlight_block(tok.content, lang)

    @staticmethod
    def _code_block(tokens, idx, options, env) -> str:
        body = tokens[idx].content
        if looks_like_code(body):
            return highlight_block(body, "")
        return f'<pre class="eq">{typeset_math(html.escape(body.rstrip(), quote=False))}</pre>\n'

    def _link_open(self, tokens, idx, options, env) -> str:
        tok = tokens[idx]
        href = tok.attrGet("href") or ""
        new, ref = self.routes.resolve(href, env["src"], env["page"])
        if ref is not None:
            env["links"].append(ref)
        tok.attrSet("href", new)
        if ref is None and href.startswith(("http://", "https://")):
            tok.attrSet("rel", "noopener")
            tok.attrSet("class", "ext")
        return self.md.renderer.renderToken(tokens, idx, options, env)

    def _heading_close(self, tokens, idx, options, env) -> str:
        tok = tokens[idx]
        hid = tok.meta.get("id", "")
        show = self.heading_anchors and tok.tag != "h1"
        link = f'<a class="anchor" href="#{hid}" aria-label="Link to this section">#</a>' if show else ""
        return f"{link}</{tok.tag}>\n"

    # -- public -----------------------------------------------------------------
    def render(self, text: str, src: PurePosixPath, page: PurePosixPath, *, id_prefix: str = "") -> RenderedMarkdown:
        """Render one file. `id_prefix` namespaces heading ids, for documents
        that concatenate several files (the PDF books)."""
        env = {"src": src, "page": page, "links": [], "headings": [], "id_prefix": id_prefix}
        tokens = self.md.parse(text, env)
        body = self.md.renderer.render(tokens, self.md.options, env)
        headings: list[Heading] = env["headings"]
        title = next((h.text for h in headings if h.level == 1), src.stem)
        return RenderedMarkdown(
            html=body,
            title=title,
            headings=headings,
            ids={h.id for h in headings} | set(re.findall(r'\sid="([^"]+)"', body)),
            links=env["links"],
            sections=self._sections(tokens, title),
            summary=self._summary(tokens),
        )

    def _summary(self, tokens: list[Token]) -> str:
        """First paragraph after the H1, as plain text (course card blurbs)."""
        seen_h1 = False
        for i, tok in enumerate(tokens):
            if tok.type == "heading_open" and tok.tag == "h1":
                seen_h1 = True
            elif seen_h1 and tok.type == "paragraph_open" and tok.level == 0:
                return " ".join(_plain(tokens[i + 1].children).split())
        return ""

    @staticmethod
    def _sections(tokens: list[Token], title: str) -> list[Section]:
        """Split the document into searchable sections at h1–h3."""
        sections = [Section(title, "")]
        chapter = ""
        for i, tok in enumerate(tokens):
            if tok.type == "heading_open" and tok.tag in ("h1", "h2", "h3"):
                text = _plain(tokens[i + 1].children).strip()
                anchor = "" if tok.tag == "h1" else tok.attrGet("id")
                if tok.tag == "h2":
                    chapter = text
                elif tok.tag == "h3" and chapter:
                    text = f"{chapter} › {text}"  # "Exercises" alone says nothing
                sections.append(Section(text, anchor))
            elif tok.type == "inline" and tokens[i - 1].type != "heading_open":
                sections[-1].text.append(_plain(tok.children))
        return [s for s in sections if s.text or s.anchor]



