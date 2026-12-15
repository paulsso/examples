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

import ssg.book as book_mod  # noqa: E402
import ssg.notebook as notebook_mod  # noqa: E402
import theory_check  # noqa: E402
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
            "ℓ_n = O(h^{p+1})": "math", "e^{Lt}": "math", "ℏω": "math",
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
        self.assertEqual(typeset_prose("Σ_{n=1}^{N}"), "Σ<sub>n=1</sub><sup>N</sup>")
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
                    "kubernetes-devsecops": 12, "python-audio": 13, "python-fluids": 12, "rust-embedded": 15,
                    "quantum-field-dynamics": 12,
                    "quantum-field-theory": 12,
                    "advanced-quantum-mechanics": 12,
                    "quantum-mechanics": 12,
                    "radar-engineering": 12,
                    "statistical-inference": 12}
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
    """The PDF books: structure, citations instead of hyperlinks, print fonts."""

    @classmethod
    def setUpClass(cls):
        cls.config = load_config(SITE / "site.toml")
        cls.site = Site(REPO, cls.config)
        cls.site.discover()
        cls.site.prepare()
        cls.books = {c.dir: assemble(cls.site, c) for c in cls.site.courses}

    def resolve(self, href, src="python-audio/THEORY.md"):
        links = BookLinks("python-audio", self.site.routes)
        return links.resolve(href, PurePosixPath(src), PurePosixPath("python-audio/book.html"))[0]

    def test_links_inside_the_book_become_cross_references(self):
        self.assertEqual(self.resolve("DOCUMENTATION.md#chapter-8--the-fft"), "xref:ref-chapter-8--the-fft")
        self.assertEqual(self.resolve("DOCUMENTATION.md"), "xref:appendix-b")
        self.assertEqual(self.resolve("#two-interfaces"), "xref:two-interfaces")
        self.assertEqual(self.resolve("THEORY.md#further-reading", "python-audio/README.md"), "xref:bibliography")

    def test_links_elsewhere_become_citations(self):
        self.assertEqual(self.resolve("theory_examples.py"), "site:python-audio/code/theory_examples.py.html")
        self.assertEqual(self.resolve("../rust-embedded/"), "site:rust-embedded/index.html")
        self.assertEqual(self.resolve("https://example.org/x"), "url:https://example.org/x")
        self.assertTrue(self.resolve("no-such-file.md").startswith("missing:"))

    def test_surnames_from_references(self):
        cases = {
            'C. E. Shannon, "Communication in the Presence of Noise", <em>Proc. IRE</em>, 1949.': ["Shannon"],
            "J. O. Smith III, <em>Introduction to Digital Filters</em>, 2007.": ["Smith"],
            "B. A. Davey and H. A. Priestley, <em>Introduction to Lattices and Order</em> (2002).": ["Davey", "Priestley"],
            'W. E. Vesely et al., <em>Fault Tree Handbook</em> (1981).': ["Vesely"],
            "<em>The Kubernetes documentation</em>, 2024.": [],
        }
        for entry, surnames in cases.items():
            with self.subTest(entry=entry):
                self.assertEqual(book_mod.parse_surnames(entry), surnames)

    def test_autocite_first_mention_per_chapter_and_never_in_code(self):
        bib = book_mod.Bibliography()
        bib.add_work('L. Onsager, "Crystal statistics", <em>Phys. Rev.</em>, 1944.', "")
        bib.add_work('W. Kahan, "Further remarks on reducing truncation errors", 1965.', "")
        out = bib.autocite("<p>Onsager's exact solution (1944) agrees. Onsager again. "
                           "<code>Kahan</code> in code, then Kahan's summation.</p>")
        self.assertEqual(out.count("[1]"), 1)
        self.assertIn("(1944)\u00a0<span class=\"cite\">[1]</span>", out)
        self.assertIn("<code>Kahan</code> in code", out)
        self.assertIn("Kahan's\u00a0<span class=\"cite\">[2]</span> summation", out)

    def test_autocite_does_not_cite_the_wrong_work(self):
        bib = book_mod.Bibliography()
        bib.add_work("J. B. Johnson, <em>Thermal agitation of electricity in conductors</em>, Physical Review, 1928.", "")
        bib.add_work("H. M. Finn and R. S. Johnson, <em>Adaptive detection mode</em>, RCA Review, 1968.", "")
        bib.add_work("S. Sherman, <em>Monopulse Principles and Techniques</em>, Artech House, 1984.", "")
        bib.add_work("H. Nyquist, <em>Thermal agitation of electric charge in conductors</em>, Physical Review, 1928.", "")
        bib.add_work("O. Klein and Y. Nishina, <em>\u00dcber die Streuung von Strahlung</em>, Zeitschrift f\u00fcr Physik, 1929.", "")
        bib.add_work("M. Aizenman and H. Duminil-Copin, <em>Marginal triviality</em>, Annals of Mathematics, 2021.", "")
        out = bib.autocite("<p>CFAR (Finn and Johnson 1968) uses the Sherman\u2013Morrison formula below the "
                           "Nyquist rate; the Klein\u2013Gordon equation; Aizenman (1981) proved it.</p>")
        self.assertIn("Finn and Johnson 1968)\u00a0<span class=\"cite\">[2]</span>", out)
        self.assertNotIn("[1]", out)  # Johnson 1928 is not "Finn and Johnson 1968"
        self.assertNotIn("[3]", out)  # Sherman's book is not the Sherman\u2013Morrison formula
        self.assertNotIn("[4]", out)  # nor is the Nyquist rate Nyquist's noise paper
        self.assertNotIn("[5]", out)  # Klein\u2013Nishina is not Klein\u2013Gordon
        self.assertNotIn("[6]", out)  # a 2021 paper is not "Aizenman (1981)"
        out = bib.autocite("<p>Johnson (1928) measured it; Klein\u2013Nishina scattering; Lotka\u2013Volterra.</p>")
        self.assertIn("Johnson (1928)\u00a0<span class=\"cite\">[1]</span>", out)
        self.assertIn("Klein\u00a0<span class=\"cite\">[5]</span>\u2013Nishina", out)

    def test_autocite_tells_same_name_and_year_apart_by_coauthors(self):
        bib = book_mod.Bibliography()
        bib.add_work("H. B. Nielsen and M. Ninomiya, <em>Absence of neutrinos on a lattice</em>, Nuclear Physics B, 1981.", "")
        bib.add_work("N. K. Nielsen, <em>Asymptotic freedom as a spin effect</em>, American Journal of Physics, 1981.", "")
        bib.add_work("Y. Bar-Shalom, X. R. Li and T. Kirubarajan, <em>Estimation</em>, Wiley, 2001.", "")
        bib.add_work("Y. Bar-Shalom and E. Tse, <em>Tracking in a cluttered environment</em>, Automatica, 1975.", "")
        out = bib.autocite("<p>Nielsen and Ninomiya (1981) proved it.</p>")
        self.assertIn("(1981)\u00a0<span class=\"cite\">[1]</span>", out)
        out = bib.autocite("<p>A spin picture (Nielsen 1981) helps.</p>")
        self.assertIn("1981)\u00a0<span class=\"cite\">[2]</span>", out)
        out = bib.autocite("<p>IMM filters (Bar-Shalom et al. 2001) switch.</p>")
        self.assertIn("2001)\u00a0<span class=\"cite\">[3]</span>", out)
        self.assertNotIn("[4]", out)

    def test_bibliography_year_is_not_a_volume_number(self):
        bib = book_mod.Bibliography()
        e = bib.add_work("D. Abrahams, <em>Exception-Safety</em>, Lecture Notes in Computer Science 1766, Springer, 2000.", "")
        self.assertEqual(e.year, "2000")
        e = bib.add_work('R. E. Tarjan, "Set union", <em>JACM</em>, 1975; R. E. Tarjan and J. van Leeuwen, 1984.', "")
        self.assertEqual(e.year, "1975")

    def test_file_names_become_book_parts(self):
        self.assertEqual(book_mod.name_files("<p>DOCUMENTATION.md explains what; see <code>README.md</code>.</p>"),
                         "<p>Appendix B explains what; see Appendix A.</p>")
        self.assertEqual(book_mod.name_files("<p>THEORY.md is long. Every number in THEORY.md.</p>"),
                         "<p>This book is long. Every number in this book.</p>")
        self.assertIn("THEORY.md", book_mod.name_files("<pre>see THEORY.md</pre>"))
        self.assertEqual(book_mod.name_files("<p>This companion explains why; the companion matrix stays.</p>"),
                         "<p>This book explains why; the companion matrix stays.</p>")

    def test_print_fonts_avoid_unicode_range_splits(self):
        # WeasyPrint draws the wrong glyphs across unicode-range splits (beta printed as A-umlaut).
        css, stacks = book_font_css()
        self.assertNotIn("unicode-range", css)
        self.assertIn("'Source Serif greek'", stacks["Source Serif"])
        self.assertTrue(stacks["Source Serif"].startswith("'Source Serif latin'"))

    def test_every_book_is_theory_first_with_no_hyperlinks(self):
        for cdir, book in self.books.items():
            with self.subTest(course=cdir):
                self.assertEqual(book.problems, [])
                self.assertNotIn("<a ", book.html)
                kinds = [d.kind for d in book.divisions]
                self.assertEqual(kinds[-1], "bibliography")
                self.assertEqual(kinds[-3:-1], ["appendix", "appendix"])
                chapters = [d for d in book.divisions if d.label.startswith("Chapter")]
                self.assertEqual(len(chapters), self.site.course(cdir).chapters)
                self.assertEqual([int(d.label.split()[1]) for d in chapters], list(range(1, len(chapters) + 1)))
                self.assertLess(kinds.index("chapter"), kinds.index("appendix"))
                self.assertGreater(len(book.bibliography.entries), 10)
                self.assertNotIn("further-reading", book.html)

    @unittest.skipUnless(__import__("importlib.util").util.find_spec("weasyprint"), "WeasyPrint not installed")
    def test_renders_a_real_pdf_without_hyperlinks(self):
        from weasyprint import HTML
        from ssg.build import ASSETS
        document = HTML(string=self.books["c-programming"].html, base_url=str(ASSETS) + "/").render()
        self.assertGreater(len(document.pages), 20)
        # WeasyPrint's own record of link annotations (internal and external), page by page.
        self.assertEqual(sum(len(page.links) for page in document.pages), 0)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "book.pdf"
            document.write_pdf(out)
            self.assertTrue(out.read_bytes().startswith(b"%PDF"))


class BookModeTest(unittest.TestCase):
    """A course with book/ chapters: they replace THEORY.md as the main text."""

    CHAPTER = """# Chapter {n} — Topic {n}

Opening of chapter {n}. Onsager (1944) found it; see [the other chapter]({other}#{o}1-first-{o}).

## {n}.1 First {n}

### {n}.1.1 Section

#### A topic

**Example {n}.1** (one).

```text
value {n}
```

#### Exercises

**Exercise {n}.1.** Q.

**Exercise {n}.2.** Q.

## Further reading

- L. Onsager, "Crystal statistics", *Phys. Rev.*, 1944.
"""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        repo = Path(cls.tmp.name)
        c = repo / "demo"
        (c / "book").mkdir(parents=True)
        (c / "README.md").write_text("# Demo Course\n\nA demo.\n\n## Running\n\nRun it.\n")
        (c / "DOCUMENTATION.md").write_text("# Demo — Docs\n\n## Chapter 1 — One\n\nFunctions.\n")
        (c / "THEORY.md").write_text("# Demo — Theory\n\n## Chapter 1 — One\n\nShort.\n\n"
                                     "## Further reading\n\n- L. Onsager, \"Crystal statistics\", *Phys. Rev.*, 1944.\n"
                                     "- T. Only, *A Theory-Only Monograph*, 1999.\n")
        (c / "book" / "01-one.md").write_text(cls.CHAPTER.format(n=1, other="02-two.md", o=2))
        (c / "book" / "02-two.md").write_text(cls.CHAPTER.format(n=2, other="01-one.md", o=1))
        (repo / "site.toml").write_text('[site]\nname = "t"\nbase_url = "https://example.org"\n'
                                        '[[tracks]]\ntitle = "T"\ncourses = [{ dir = "demo", short = "Demo" }]\n')
        cls.config = load_config(repo / "site.toml")
        cls.site = build(repo, cls.config, repo / "_site")
        cls.out = repo / "_site"
        cls.book = assemble(cls.site, cls.site.course("demo"))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_website_has_a_page_per_chapter(self):
        course = self.site.course("demo")
        self.assertEqual([p.nav_title for p in course.book], ["1. Topic 1", "2. Topic 2"])
        self.assertTrue((self.out / "demo" / "book" / "02-two.html").is_file())
        overview = (self.out / "demo" / "index.html").read_text()
        self.assertIn("side-book", overview)

    def test_links_to_theory_chapters_go_to_book_chapters(self):
        links = BookLinks("demo", self.site.routes, {"THEORY.md": ("", "chapter-1", "this book")})
        links.book_chapters = {1, 2}
        src, page = PurePosixPath("demo/DOCUMENTATION.md"), PurePosixPath("demo/book.html")
        self.assertEqual(links.resolve("THEORY.md#chapter-2--two", src, page)[0], "xref:chapter-2")
        self.assertEqual(links.resolve("THEORY.md#chapter-9--nine", src, page)[0], "xref:chapter-9--nine")

    def test_pdf_main_text_is_the_book(self):
        self.assertEqual(self.book.problems, [])
        kinds = [(d.kind, d.label) for d in self.book.divisions]
        self.assertEqual(kinds, [("chapter", "Chapter 1"), ("chapter", "Chapter 2"),
                                 ("appendix", "Appendix A"), ("appendix", "Appendix B"), ("bibliography", "")])
        self.assertEqual(self.book.divisions[0].subheads()[0][1:], ("1.1", "First 1"))
        self.assertIn('class="xref" data-ref="#b2-21-first-2"', self.book.html)  # page reference to chapter 2
        self.assertNotIn("<a ", self.book.html)

    def test_further_reading_merges_into_one_bibliography(self):
        works = [e for e in self.book.bibliography.entries if not e.url]
        self.assertEqual(len(works), 1)  # both chapters list the same work
        self.assertIn("[1]", self.book.divisions[0].body)  # Onsager (1944) is cited

    def test_theory_reading_list_is_left_out_of_a_book(self):
        # THEORY.md is not printed when the course has book chapters, so its list
        # would only add second copies (worded differently) of the chapters' works.
        self.assertNotIn("Theory-Only", self.book.html)

    def test_same_work_worded_differently_is_one_entry(self):
        bib = book_mod.Bibliography()
        a = bib.add_work("C. Ericson, <em>Real-Time Collision Detection</em>, Morgan Kaufmann, 2005.", "Chapter 11")
        b = bib.add_work("C. Ericson, <em>Real-Time Collision Detection</em> (2005) — chapters 4 and 5.", "Chapter 3")
        c = bib.add_work("C. Ericson, <em>Real-Time Collision Detection</em>, 2004.", "")  # a different year
        d = bib.add_work('L. Onsager, "Crystal statistics", <em>Phys. Rev.</em>, 1944.', "")
        e = bib.add_work('L. Onsager, "Crystal statistics", <em>Phys. Rev.</em>, 1944.', "")
        self.assertIs(a, b)
        self.assertIsNot(a, c)  # editions differ in year and stay separate
        self.assertIs(d, e)
        f = bib.add_work("D. E. Knuth, <em>The Art of Computer Programming, Vol. 3: Sorting and Searching</em>, 1998.", "")
        g = bib.add_work("D. E. Knuth, <em>The Art of Computer Programming, Volume 3: Sorting and Searching</em>, "
                         "2nd ed., Addison-Wesley, 1998.", "")
        h = bib.add_work("D. E. Knuth, <em>The Art of Computer Programming, Volume 1: Fundamental Algorithms</em>, "
                         "1997.", "")
        self.assertIs(f, g)
        self.assertIsNot(f, h)
        self.assertEqual([x.n for x in bib.entries], [1, 2, 3, 4, 5])


class NotebookTest(unittest.TestCase):
    """A course with a Jupyter notebook: rendered as a page, linked and checked."""

    NOTEBOOK = {
        "cells": [
            {"cell_type": "markdown", "metadata": {},
             "source": ["# Chapter 1 — Waves\n", "\n", "See [the theory](../THEORY.md#chapter-1--one).\n",
                        "\n", "## Setup\n"]},
            {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
             "source": "import math\nprint(math.pi)"},
            {"cell_type": "code", "metadata": {}, "execution_count": 1,
             "outputs": [{"output_type": "stream", "name": "stdout", "text": ["3.14159\n"]}],
             "source": ["x = 1"]},
        ],
        "metadata": {"kernelspec": {"name": "python3", "language": "python"}},
        "nbformat": 4, "nbformat_minor": 5,
    }

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        repo = Path(cls.tmp.name)
        c = repo / "demo"
        (c / "notebooks").mkdir(parents=True)
        (c / "README.md").write_text("# Demo Course\n\nA demo. [Notebook](notebooks/ch01-waves.ipynb).\n")
        (c / "DOCUMENTATION.md").write_text("# Demo — Docs\n\n## Chapter 1 — One\n\nFunctions.\n")
        (c / "THEORY.md").write_text("# Demo — Theory\n\n## Chapter 1 — One\n\nShort.\n")
        (c / "notebooks" / "ch01-waves.ipynb").write_text(json.dumps(cls.NOTEBOOK))
        (repo / "site.toml").write_text('[site]\nname = "t"\nbase_url = "https://example.org"\n'
                                        '[[tracks]]\ntitle = "T"\ncourses = [{ dir = "demo", short = "Demo" }]\n')
        cls.config = load_config(repo / "site.toml")
        cls.site = build(repo, cls.config, repo / "_site")
        cls.out = repo / "_site"

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_notebook_page_shows_cells_not_json(self):
        page = (self.out / "demo" / "code" / "notebooks" / "ch01-waves.ipynb.html").read_text()
        self.assertIn("Chapter 1 — Waves", page)
        self.assertIn('data-lang="Python"', page)
        self.assertIn("3.14159", page)                   # a saved text output
        self.assertNotIn("execution_count", page)        # not the raw JSON
        self.assertIn("theory.html#chapter-1--one", page)  # its links are rewritten (and checked)

    def test_notebook_as_a_script_for_print(self):
        script = notebook_mod.to_script(json.dumps(self.NOTEBOOK))
        self.assertTrue(script.startswith("# %% [markdown]\n# # Chapter 1 — Waves"))
        self.assertIn("# %%\nimport math\nprint(math.pi)", script)


class TheoryCheckTest(unittest.TestCase):
    """site/theory_check.py: the THEORY.md format the new-course skill writes."""

    GOOD = (
        "# Demo — Theory Companion\n\nIntro.\n\n"
        "## Chapter 1 — One\n\n### Theory\nx\n\n### Worked example\n```text\nout\n```\n\n"
        "### Exercises\n1. q\n\n<details><summary>Answers</summary>\n\n1. a\n</details>\n\n"
        "### Test sketch\n```python\n# ### not a heading\nassert True\n```\n\n"
        "## Further reading\n\n- A. Author, *Title*, Publisher, 2000.\n"
    )

    def errors(self, text):
        errs = []
        n = theory_check.check_theory(text, errs)
        return n, errs

    def test_a_well_formed_companion_passes(self):
        self.assertEqual(self.errors(self.GOOD), (1, []))

    def test_missing_part_gap_and_answers_are_reported(self):
        _, errs = self.errors(self.GOOD.replace("### Test sketch", "### Sketch"))
        self.assertTrue(any("Test sketch" in e for e in errs), errs)
        _, errs = self.errors(self.GOOD.replace("Chapter 1 — One", "Chapter 2 — One"))
        self.assertTrue(any("not 1, 2, 3" in e for e in errs), errs)
        _, errs = self.errors(self.GOOD.replace("<details>", "<div>"))
        self.assertTrue(any("<details>" in e for e in errs), errs)

    def test_the_model_course_passes_the_structure_check(self):
        self.assertEqual(theory_check.main(["python-fluids", "--no-run"]), 0)


if __name__ == "__main__":
    unittest.main()
