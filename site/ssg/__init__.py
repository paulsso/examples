"""A small static-site generator for the courses in this repository.

Pipeline (see build.py):

    discover pages  ->  route table (repo path -> output path)
                    ->  render every page (Markdown / source / home)
                    ->  check every internal link and #anchor
                    ->  write HTML, assets, search index, sitemap

Every link the generator emits is relative, so the output works from any
host, any sub-path, or straight off the disk.
"""

__all__ = ["build"]
