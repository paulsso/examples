"""Site configuration (site/site.toml) as typed objects."""

from __future__ import annotations

import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import urlparse


@dataclass(frozen=True)
class CourseConfig:
    dir: str
    short: str
    lang: str
    track: str


@dataclass(frozen=True)
class TrackConfig:
    title: str
    blurb: str
    courses: tuple[CourseConfig, ...]


@dataclass(frozen=True)
class SiteConfig:
    name: str
    tagline: str
    base_url: str
    repo_url: str = ""
    repo_branch: str = "main"
    tracks: tuple[TrackConfig, ...] = field(default_factory=tuple)

    @property
    def base_path(self) -> str:
        """URL path the site is served under ('/' at a domain root)."""
        path = urlparse(self.base_url).path or "/"
        return path if path.endswith("/") else path + "/"

    @property
    def courses(self) -> list[CourseConfig]:
        return [c for t in self.tracks for c in t.courses]

    def absolute(self, site_path: str) -> str:
        return self.base_url.rstrip("/") + "/" + site_path.lstrip("/")


def load_config(path: Path) -> SiteConfig:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    site = data["site"]
    tracks = tuple(
        TrackConfig(
            title=t["title"],
            blurb=t.get("blurb", ""),
            courses=tuple(
                CourseConfig(dir=c["dir"], short=c.get("short", c["dir"]), lang=c.get("lang", ""), track=t["title"])
                for c in t["courses"]
            ),
        )
        for t in data.get("tracks", [])
    )
    dirs = [c.dir for t in tracks for c in t.courses]
    if len(dirs) != len(set(dirs)):
        raise ValueError(f"{path}: a course is listed in more than one track")
    return SiteConfig(
        name=site["name"],
        tagline=site.get("tagline", ""),
        base_url=site["base_url"],
        repo_url=site.get("repo_url", "").rstrip("/"),
        repo_branch=site.get("repo_branch", "main"),
        tracks=tracks,
    )
