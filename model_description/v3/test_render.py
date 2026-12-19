"""Regression checks for the portable manual and the historical paper pages."""

from __future__ import annotations

import hashlib
from html.parser import HTMLParser
from pathlib import Path
import unittest
from urllib.parse import unquote, urlsplit

from _md_to_html import Navigation, OUTPUT, SOURCE, render


class FileLinks(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.paths: list[str] = []

    def handle_starttag(self, tag, attrs):
        for name, value in attrs:
            if name in {"href", "src"} and value:
                parsed = urlsplit(value)
                if parsed.path and not parsed.scheme and not parsed.netloc:
                    self.paths.append(unquote(parsed.path))


class ManualTests(unittest.TestCase):
    def test_current_offline_render(self):
        source = SOURCE.read_text(encoding="utf-8")
        html = OUTPUT.read_text(encoding="utf-8")
        self.assertEqual(render(source), html)
        self.assertIn(hashlib.sha256(source.encode("utf-8")).hexdigest(), html)
        self.assertIn('id="contents"', html)
        self.assertIn("<table", html)
        self.assertIn("<math ", html)
        self.assertNotIn("AMRFORMULA", html)
        self.assertNotIn("<merror", html)
        links = Navigation()
        links.feed(html)
        links.close()
        self.assertFalse(links.targets - links.ids)

    def test_invalid_target(self):
        with self.assertRaisesRegex(ValueError, "Broken manual links"):
            render("# Example\n\n## Contents\n\n[Missing](#nowhere)")

    def test_math_does_not_eat_markdown(self):
        page = render("# Example\n\n## Contents\n\nAn $x_1$ term.\n\n$$x^2$$")
        self.assertIn("<msub>", page)
        self.assertIn("<msup>", page)
        self.assertIn(" term.", page)

    def test_local_destinations(self):
        checkout = next(parent for parent in SOURCE.parents if (parent / "Cargo.toml").is_file())
        pages = [OUTPUT]
        for name in ("paper_tables", "paper_tables_resistance_targets_v2"):
            papers = checkout / name
            self.assertTrue((papers / "index.html").is_file(), name)
            pages.extend(papers.rglob("*.html"))
        for page in pages:
            links = FileLinks()
            links.feed(page.read_text(encoding="utf-8"))
            links.close()
            for relative in links.paths:
                with self.subTest(page=page.name, link=relative):
                    target = (page.parent / relative).resolve()
                    self.assertTrue(target.is_relative_to(checkout))
                    self.assertTrue(target.is_file(), target)


if __name__ == "__main__":
    unittest.main()
