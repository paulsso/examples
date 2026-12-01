"""Tests for the site generator. Run: python3 -m unittest discover -s site/tests

Unit tests cover the pieces (slugs, routing, typesetting rules, rendering);
the integration test builds the real site and crawls its output with an
independent link checker that does not trust the generator's route table.
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit

SITE = Path(__file__).resolve().parent.parent
REPO = SITE.parent
sys.path.insert(0, str(SITE))

from ssg.book import BookLinks, assemble, book_font_css  # noqa: E402
from ssg.build import Site, build  # noqa: E402
from ssg.config import load_config  # noqa: E402
from ssg.highlight import highlight_block, highlight_file  # noqa: E402
from ssg.markdown import MarkdownRenderer, inline_code_kind, looks_like_code, typeset_prose  # noqa: E402
from ssg.routes import RouteTable, rel_href  # noqa: E402
from ssg.slug import Slugger, github_slug  # noqa: E402


class SlugTests(unittest.TestCase):
    def test_matches_github_for_course_headings(self):
        cases = {
            "Chapter 1 — Digital audio in pure Python": "chapter-1--digital-audio-in-pure-python",
            "Foundations project — A# minor Lorenz attractor": "foundations-project--a-minor-lorenz-attractor",
            "`fm_osc(carrier, modulator)` / `demo_fm()`": "fm_osccarrier-modulator--demo_fm",
            "Chapter 11 — Timestep budgets: diffusion as imaginary-time Schrödinger":
                "chapter-11--timestep-budgets-diffusion-as-imaginary-time-schrödinger",
            "4. Dijkstra's Algorithm": "4-dijkstras-algorithm",
        }
        for text, slug in cases.items():
            with self.subTest(text=text):
                self.assertEqual(github_slug(text.replace("`", "")), slug)

    def test_duplicates_get_numeric_suffixes(self):
        s = Slugger()
        self.assertEqual([s.slug("Theory"), s.slug("Theory"), s.slug("Theory")], ["theory", "theory-1", "theory-2"])

    def test_empty_heading_still_gets_an_id(self):
        self.assertEqual(Slugger().slug("—"), "section")


class RouteTests(unittest.TestCase):
    def setUp(self):
        self.rt = RouteTable()
        self.rt.add_file("README.md", "index.html")
        self.rt.add_dir(".", "index.html")
        self.rt.add_file("audio/README.md", "audio/index.html")
        self.rt.add_dir("audio", "audio/index.html")
        self.rt.add_file("audio/THEORY.md", "audio/theory.html")
        self.rt.add_file("audio/main.py", "audio/code/main.py.html")
        self.rt.add_dir("audio/solutions", "audio/index.html", "source-files")
        self.src, self.page = PurePosixPath("audio/THEORY.md"), PurePosixPath("audio/theory.html")

    def test_rel_href(self):
        self.assertEqual(rel_href("audio/theory.html", "audio/index.html"), "theory.html")
        self.assertEqual(rel_href("fluids/index.html", "audio/code/x.py.html"), "../../fluids/index.html")
        self.assertEqual(rel_href("index.html", "index.html"), "index.html")

    def test_file_dir_and_anchor_links(self):
        resolve = lambda h: self.rt.resolve(h, self.src, self.page)[0]  # noqa: E731
        self.assertEqual(resolve("main.py"), "code/main.py.html")
        self.assertEqual(resolve("README.md#running"), "index.html#running")
        self.assertEqual(resolve("../audio/"), "index.html")
        self.assertEqual(resolve("solutions/"), "index.html#source-files")
        self.assertEqual(resolve("../README.md"), "../index.html")

    def test_external_links_are_untouched_and_unchecked(self):
        href, ref = self.rt.resolve("https://example.org/a.md", self.src, self.page)
        self.assertEqual(href, "https://example.org/a.md")
        self.assertIsNone(ref)

    def test_unknown_target_is_reported(self):
        _, ref = self.rt.resolve("nope.md", self.src, self.page)
        self.assertIsNone(ref.target)

    def test_percent_encoded_fragment_is_decoded_for_checking(self):
        _, ref = self.rt.resolve("#schr%C3%B6dinger", self.src, self.page)
        self.assertEqual(ref.fragment, "schrödinger")


class TypesettingTests(unittest.TestCase):
    def test_inline_code_classification(self):
        cases = {
            "f": "var", "x′": "var",
            "J_n(β)": "math", "Δt·Δf ≥ 1/(4π)": "math", "O(n log n)": "math",
            "x(t + T/2) = -x(t)": "math", "2^k": "math", "1/(n+1)": "math",
            "PhaseOscillator": "code", "make theory": "code", "u32::MAX >> (32 − WIDTH)": "code",
            "f(x) == f(x)": "code", "a *= 0.5": "code", "-O2 -S": "code", "-1L < 1u": "code",
            "if (x + 1 < x)": "code", "i++": "code", "width() == w ∧ height() == w": "code",
            "0x1.999999999999ap-4": "code", "bessel_j": "code",
        }
        for text, kind in cases.items():
            with self.subTest(text=text):
                self.assertEqual(inline_code_kind(text), kind)

    def test_prose_super_and_subscripts(self):
        self.assertEqual(typeset_prose("ε^{1/2}"), "ε<sup>1/2</sup>")
        self.assertEqual(typeset_prose("x_{k−c}"), "x<sub>k−c</sub>")
        self.assertEqual(typeset_prose("2^k and n^2"), "2<sup>k</sup> and n<sup>2</sup>")
        self.assertEqual(typeset_prose("a ^ b"), "a ^ b")  # XOR with spaces: untouched
        self.assertEqual(typeset_prose("make_range"), "make_range")  # identifiers: untouched

    def test_equation_blocks_are_not_mistaken_for_code(self):
        eq = "E₀(h) ≈ (h²/6)|f‴| + u|f|/h   ⇒  h* ~ ε^{1/3}, E₀* ~ ε^{2/3}\n"
        self.assertFalse(looks_like_code(eq))
        self.assertTrue(looks_like_code("for (int i = 0; i < n; i++) {\n    x += i;\n}\n"))
        self.assertTrue(looks_like_code("#include <stdio.h>\n"))


class RenderTests(unittest.TestCase):
    def setUp(self):
        rt = RouteTable()
        rt.add_file("c/DOCUMENTATION.md", "c/documentation.html")
        rt.add_file("c/main.c", "c/code/main.c.html")
        self.r = MarkdownRenderer(rt)

    def render(self, text):
        return self.r.render(text, PurePosixPath("c/THEORY.md"), PurePosixPath("c/theory.html"))

    def test_headings_links_tables_and_blocks(self):
        out = self.render(
            "# Title\n\nFirst paragraph is the summary.\n\n"
            "## Chapter 1 — Start\n\nSee [the text](DOCUMENTATION.md#chapter-1) and [code](main.c).\n\n"
            "| a | b |\n|---|---|\n| 1 | 2 |\n\n"
            "```c\nint x;\n```\n\n```\noutput line\n```\n\n"
            "<details><summary>Answer</summary>\n\n**42**\n\n</details>\n"
        )
        self.assertEqual(out.title, "Title")
        self.assertEqual(out.summary, "First paragraph is the summary.")
        self.assertIn('id="chapter-1--start"', out.html)
        self.assertIn('href="documentation.html#chapter-1"', out.html)
        self.assertIn('href="code/main.c.html"', out.html)
        self.assertIn('<div class="table-wrap"><table>', out.html)
        self.assertIn('data-lang="C"', out.html)
        self.assertIn('<div class="code out"><pre>output line</pre>', out.html)
        self.assertIn("<details><summary>Answer</summary>", out.html)
        self.assertIn("<strong>42</strong>", out.html)
        self.assertEqual([h.id for h in out.headings], ["title", "chapter-1--start"])

    def test_search_sections_carry_their_chapter(self):
        out = self.render("# T\n\n## 3. FFT\n\n### Exercises\n\nCompute it.\n")
        self.assertIn("3. FFT › Exercises", [s.title for s in out.sections])

    def test_highlighting(self):
        self.assertIn('<span class="kt">int</span>', highlight_block("int x;", "c"))
        html, n = highlight_file("a = 1\nb = 2\n", "x.py")
        self.assertEqual(n, 2)
        self.assertIn('id="L2"', html)


class _LinkCollector(HTMLParser):
    def __init__(self):
        super().__init__()
        self.refs: list[str] = []
        self.ids: set[str] = set()

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if "id" in a:
            self.ids.add(a["id"])
        for key in ("href", "src"):
            if a.get(key):
                self.refs.append(a[key])


class BuildIntegrationTest(unittest.TestCase):
    """Build the real site, then crawl the output like a browser would."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name) / "site"
        cls.config = load_config(SITE / "site.toml")
        cls.site = build(REPO, cls.config, cls.out)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_every_course_has_its_three_pages(self):
        for cc in self.config.courses:
            for name in ("index.html", "documentation.html", "theory.html"):
                with self.subTest(course=cc.dir, page=name):
                    self.assertTrue((self.out / cc.dir / name).is_file())

    def test_chapter_counts(self):
        expected = {"algorithms": 12, "analog-synthesis": 10, "c-programming": 12, "c-cpp-patterns": 12,
                    "computational-physics": 12, "cpp-game-engine": 15, "kubernetes-web": 12,
                    "kubernetes-devsecops": 12, "python-audio": 13, "python-fluids": 12, "rust-embedded": 15}
        self.assertEqual({c.dir: c.chapters for c in self.site.courses}, expected)

    def test_no_markdown_links_survive(self):
        for page in self.out.rglob("*.html"):
            parser = _LinkCollector()
            parser.feed(page.read_text(encoding="utf-8"))
            for ref in parser.refs:
                if not urlsplit(ref).scheme:
                    self.assertFalse(urlsplit(ref).path.endswith(".md"), f"{page}: {ref}")

    def test_every_relative_link_and_anchor_resolves_in_the_output(self):
        ids: dict[Path, set[str]] = {}
        refs: dict[Path, list[str]] = {}
        for page in self.out.rglob("*.html"):
            parser = _LinkCollector()
            parser.feed(page.read_text(encoding="utf-8"))
            ids[page.resolve()], refs[page.resolve()] = parser.ids, parser.refs
        broken = []
        for page, page_refs in refs.items():
            if page.name == "404.html":
                continue  # root-absolute by design; served at arbitrary paths
            for ref in page_refs:
                parts = urlsplit(ref)
                if parts.scheme or ref.startswith("//"):
                    continue
                target = (page.parent / unquote(parts.path)).resolve() if parts.path else page
                if not target.exists():
                    broken.append(f"{page.relative_to(self.out.resolve())}: {ref}")
                elif parts.fragment and target.suffix == ".html" and unquote(parts.fragment) not in ids.get(target, set()):
                    broken.append(f"{page.relative_to(self.out.resolve())}: {ref} (missing anchor)")
        self.assertEqual(broken, [])

    def test_search_index_is_valid_and_complete(self):
        js = (self.out / "assets" / "search-index.js").read_text(encoding="utf-8")
        self.assertTrue(js.startswith("window.SEARCH_INDEX="))
        entries = json.loads(js[len("window.SEARCH_INDEX="):].rstrip().rstrip(";"))
        urls = {e["u"].split("#")[0] for e in entries}
        for cc in self.config.courses:
            self.assertIn(f"{cc.dir}/theory.html", urls)
        for e in entries:
            self.assertTrue((self.out / e["u"].split("#")[0]).is_file(), e["u"])

    def test_sitemap_lists_every_page_but_404(self):
        sitemap = (self.out / "sitemap.xml").read_text(encoding="utf-8")
        pages = [p for p in self.site.pages if p.kind != "404"]
        self.assertEqual(sitemap.count("<loc>"), len(pages))
        self.assertIn(f"<loc>{self.config.base_url}/index.html</loc>", sitemap)

    def test_output_directory_is_self_contained(self):
        for page in self.out.rglob("*.html"):
            text = page.read_text(encoding="utf-8")
            for bad in ('src="http', "fonts.googleapis", "cdn."):
                self.assertNotIn(bad, text, f"{page} loads a remote resource")


class BookTests(unittest.TestCase):
    """The PDF books: link policy, print fonts, and every book's link integrity."""

    @classmethod
    def setUpClass(cls):
        cls.config = load_config(SITE / "site.toml")
        cls.site = Site(REPO, cls.config)
        cls.site.discover()
        cls.site.prepare()

    def links(self):
        parts = {PurePosixPath("python-audio/THEORY.md"): "theory",
                 PurePosixPath("python-audio/DOCUMENTATION.md"): "text"}
        return BookLinks(parts, self.site.routes, self.site)

    def test_links_between_parts_stay_inside_the_pdf(self):
        src, page = PurePosixPath("python-audio/THEORY.md"), PurePosixPath("python-audio/book.html")
        href, ref = self.links().resolve("DOCUMENTATION.md#chapter-8--the-fft", src, page)
        self.assertEqual(href, "#text-chapter-8--the-fft")
        self.assertEqual(ref.fragment, "text-chapter-8--the-fft")
        self.assertEqual(self.links().resolve("#theory", src, page)[0], "#theory-theory")

    def test_links_elsewhere_become_absolute_website_links(self):
        src, page = PurePosixPath("python-audio/THEORY.md"), PurePosixPath("python-audio/book.html")
        base = self.config.base_url
        self.assertEqual(self.links().resolve("theory_examples.py", src, page),
                         (f"{base}/python-audio/code/theory_examples.py.html", None))
        self.assertEqual(self.links().resolve("../rust-embedded/", src, page)[0], f"{base}/rust-embedded/index.html")

    def test_print_fonts_avoid_unicode_range_splits(self):
        # WeasyPrint draws the wrong glyphs across unicode-range splits (beta printed as A-umlaut).
        css, stacks = book_font_css()
        self.assertNotIn("unicode-range", css)
        self.assertIn("'Source Serif greek'", stacks["Source Serif"])
        self.assertTrue(stacks["Source Serif"].startswith("'Source Serif latin'"))

    def test_every_book_assembles_without_broken_links(self):
        for course in self.site.courses:
            with self.subTest(course=course.dir):
                book = assemble(self.site, course)
                self.assertEqual(book.problems, [])
                for part in ("overview", "text", "theory"):
                    self.assertIn(f'id="{part}"', book.html)
                self.assertNotIn("table-of-contents", book.html)

    @unittest.skipUnless(__import__("importlib.util").util.find_spec("weasyprint"), "WeasyPrint not installed")
    def test_renders_a_real_pdf(self):
        from ssg.book import render_pdf
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "book.pdf"
            pages = render_pdf(assemble(self.site, self.site.course("c-programming")), out)
            self.assertGreater(pages, 20)
            self.assertTrue(out.read_bytes().startswith(b"%PDF"))


if __name__ == "__main__":
    unittest.main()
