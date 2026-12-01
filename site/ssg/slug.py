"""Heading slugs that match GitHub's, so existing `#chapter-…` links keep working."""

from __future__ import annotations

import re

# GitHub keeps letters, digits, '_', '-' and spaces (Unicode-aware), drops the
# rest, lowercases, and turns each space into '-' (runs are NOT collapsed:
# "Chapter 1 — Intro" -> "chapter-1--intro").
_DROP = re.compile(r"[^\w\- ]", re.UNICODE)


def github_slug(text: str) -> str:
    return _DROP.sub("", text.strip().lower()).replace(" ", "-")


class Slugger:
    """Per-document slug allocator: repeated headings get -1, -2, … like GitHub."""

    def __init__(self) -> None:
        self._seen: dict[str, int] = {}

    def slug(self, text: str) -> str:
        base = github_slug(text) or "section"
        n = self._seen.get(base)
        if n is None:
            self._seen[base] = 0
            return base
        while True:
            n += 1
            candidate = f"{base}-{n}"
            if candidate not in self._seen:
                self._seen[base] = n
                self._seen[candidate] = 0
                return candidate
