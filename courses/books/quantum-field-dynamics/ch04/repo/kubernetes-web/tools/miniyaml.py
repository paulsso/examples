#!/usr/bin/env python3
# ============================================================================
#  miniyaml.py — a stdlib-only loader for the YAML subset Kubernetes
#  manifests actually use
# ============================================================================
#
#  PyYAML is the right tool when it is installed. This module exists so the
#  course's checkers still run on a bare python3: load_all() uses PyYAML if
#  it can be imported and falls back to the parser below otherwise.
#
#  Supported subset (everything in manifests/):
#    - multiple documents separated by '---'
#    - block mappings and block sequences (including "- key: value" items
#      and sequences indented at the same column as their parent key)
#    - flow sequences / mappings of scalars: ["a", "b"], [""], {}
#    - plain, single- and double-quoted scalars; full-line and trailing
#      comments; ints, floats, booleans and null resolved as YAML 1.1 does
#      for the common spellings
#    - folded (>) and literal (|) block scalars with clip (default),
#      strip (-) and keep (+) chomping
#
#  Not supported: anchors/aliases, tags, multi-line flow collections,
#  multi-line plain scalars, complex keys. The parser raises ValueError on
#  anything it does not understand rather than guessing.
# ============================================================================

import re

_INT = re.compile(r"^[-+]?(0|[1-9][0-9]*)$")
_FLOAT = re.compile(r"^[-+]?([0-9]+\.[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$")
_KEY = re.compile(r"""^("(?:[^"\\]|\\.)*"|'(?:[^']|'')*'|[^\s#'"\[\]{},][^#]*?)\s*:(?:\s+|$)""")


def _strip_comment(text):
    """Remove a trailing ' # comment' that is not inside quotes."""
    quote = None
    for i, ch in enumerate(text):
        if quote:
            if ch == quote:
                quote = None
        elif ch in "\"'":
            quote = ch
        elif ch == "#" and (i == 0 or text[i - 1] in " \t"):
            return text[:i].rstrip()
    return text.rstrip()


def _scalar(token):
    token = token.strip()
    if token.startswith('"') and token.endswith('"') and len(token) >= 2:
        return bytes(token[1:-1], "utf-8").decode("unicode_escape") \
            if "\\" in token else token[1:-1]
    if token.startswith("'") and token.endswith("'") and len(token) >= 2:
        return token[1:-1].replace("''", "'")
    if token in ("", "~", "null", "Null", "NULL"):
        return None
    # YAML 1.1 booleans, as PyYAML and Kubernetes' go-yaml v2 resolve them
    if token in ("true", "True", "TRUE", "yes", "Yes", "YES", "on", "On", "ON"):
        return True
    if token in ("false", "False", "FALSE", "no", "No", "NO", "off", "Off",
                 "OFF"):
        return False
    if _INT.match(token):
        return int(token)
    if _FLOAT.match(token):
        return float(token)
    return token


def _split_flow(body):
    items, depth, quote, cur = [], 0, None, ""
    for ch in body:
        if quote:
            cur += ch
            if ch == quote:
                quote = None
            continue
        if ch in "\"'":
            quote = ch
        elif ch in "[{":
            depth += 1
        elif ch in "]}":
            depth -= 1
        elif ch == "," and depth == 0:
            items.append(cur)
            cur = ""
            continue
        cur += ch
    if cur.strip():
        items.append(cur)
    return [i.strip() for i in items]


def _value(token):
    token = token.strip()
    if token.startswith("[") and token.endswith("]"):
        return [_value(t) for t in _split_flow(token[1:-1])]
    if token.startswith("{") and token.endswith("}"):
        out = {}
        for item in _split_flow(token[1:-1]):
            k, _, v = item.partition(":")
            out[_scalar(k)] = _value(v)
        return out
    if token[:1] in "[{" or token[:1] in "&*!":
        raise ValueError(f"unsupported YAML construct: {token!r}")
    return _scalar(token)


class _Parser:
    def __init__(self, text):
        # Keep raw lines: block scalars need them verbatim.
        self.raw = text.split("\n")
        self.i = 0

    # -- line helpers ---------------------------------------------------------
    def _peek(self):
        """Next significant line as (index, indent, content) or None."""
        j = self.i
        while j < len(self.raw):
            line = self.raw[j]
            stripped = line.strip()
            if stripped and not stripped.startswith("#"):
                if "\t" in line[:len(line) - len(line.lstrip())]:
                    raise ValueError(f"tab indentation at line {j + 1}")
                return j, len(line) - len(line.lstrip(" ")), \
                    _strip_comment(line.strip())
            j += 1
        return None

    # -- grammar ----------------------------------------------------------------
    def node(self, indent):
        nxt = self._peek()
        if nxt is None or nxt[1] < indent:
            return None
        _, ind, content = nxt
        if content == "-" or content.startswith("- "):
            return self.sequence(ind)
        return self.mapping(ind)

    def sequence(self, indent):
        out = []
        while True:
            nxt = self._peek()
            if nxt is None or nxt[1] != indent:
                break
            j, _, content = nxt
            if not (content == "-" or content.startswith("- ")):
                break
            rest = content[1:].lstrip()
            self.i = j + 1
            if not rest:
                out.append(self.node(indent + 1))
            elif _KEY.match(rest):
                # "- key: value" opens a mapping whose column is that of key.
                col = indent + (len(content) - len(rest))
                out.append(self.mapping(col, first=rest))
            else:
                out.append(self._inline_value(rest, indent))
        return out

    def mapping(self, indent, first=None):
        out = {}
        pending = first
        while True:
            if pending is None:
                nxt = self._peek()
                if nxt is None or nxt[1] != indent:
                    break
                j, _, content = nxt
                if content.startswith("- ") or content == "-":
                    break
                self.i = j + 1
            else:
                content, pending = pending, None
            m = _KEY.match(content)
            if not m:
                raise ValueError(f"expected 'key: value' near line {self.i}: "
                                 f"{content!r}")
            key = _scalar(m.group(1))
            rest = content[m.end():].strip()
            if rest:
                out[key] = self._inline_value(rest, indent)
            else:
                nxt = self._peek()
                if nxt is not None and nxt[1] == indent and \
                        (nxt[2].startswith("- ") or nxt[2] == "-"):
                    out[key] = self.sequence(indent)   # same-column sequence
                else:
                    out[key] = self.node(indent + 1)
        return out

    def _inline_value(self, rest, parent_indent):
        if rest[0] in ">|" and re.match(r"^[>|][-+]?$", rest):
            return self.block_scalar(rest, parent_indent)
        return _value(rest)

    def block_scalar(self, header, parent_indent):
        style, chomp = header[0], header[1:] or "clip"
        lines = []
        block_indent = None
        while self.i < len(self.raw):
            line = self.raw[self.i]
            if line.strip() == "":
                lines.append("")
                self.i += 1
                continue
            ind = len(line) - len(line.lstrip(" "))
            if block_indent is None:
                if ind <= parent_indent:
                    break
                block_indent = ind
            if ind < block_indent:
                break
            lines.append(line[block_indent:])
            self.i += 1
        # trailing blank lines belong to chomping, not content
        trailing = 0
        while lines and lines[-1] == "":
            lines.pop()
            trailing += 1
        if style == "|":
            text = "\n".join(lines)
        else:
            text = self._fold(lines)
        if not lines:
            return ""
        if chomp == "-":
            return text
        if chomp == "+":
            return text + "\n" * (1 + trailing)
        return text + "\n"

    @staticmethod
    def _fold(lines):
        """YAML 8.1.3 line folding: a break between two ordinary lines
        becomes a space, empty lines become newlines, and breaks next to
        more-indented lines are kept verbatim."""
        text, started, prev_more, empties = "", False, False, 0
        for line in lines:
            if line == "":
                empties += 1
                continue
            more = line[:1] in (" ", "\t")
            if not started:
                text += "\n" * empties
            elif empties:
                text += "\n" * (empties + (1 if (more or prev_more) else 0))
            else:
                text += "\n" if (more or prev_more) else " "
            text += line
            started, prev_more, empties = True, more, 0
        return text

def _documents(text):
    doc, docs = [], []
    for line in text.split("\n"):
        if re.match(r"^---\s*(#.*)?$", line):
            docs.append("\n".join(doc))
            doc = []
        else:
            doc.append(line)
    docs.append("\n".join(doc))
    return docs


def safe_load_all(text):
    """Parse every document in `text`; returns a list (None for empty docs)."""
    out = []
    for chunk in _documents(text):
        p = _Parser(chunk)
        value = p.node(0)
        if p._peek() is not None:
            raise ValueError(f"trailing content at line {p._peek()[0] + 1}")
        out.append(value)
    return out


def load_all(path):
    """Load all non-empty documents from a file: PyYAML if importable,
    this module otherwise. Returns (documents, backend_name)."""
    with open(path) as f:
        text = f.read()
    try:
        import yaml  # noqa: WPS433 — optional dependency by design
        return [d for d in yaml.safe_load_all(text) if d], "pyyaml"
    except ImportError:
        return [d for d in safe_load_all(text) if d], "miniyaml"
