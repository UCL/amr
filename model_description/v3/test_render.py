"""Regression checks for the portable manual and the historical paper pages."""

from __future__ import annotations

import hashlib
import re
import tomllib
from html.parser import HTMLParser
from pathlib import Path
import unittest
from urllib.parse import unquote, urlsplit

from _md_to_html import Navigation, OUTPUT, SOURCE, render
from parameter_descriptions import describe
from update_parameter_appendix import (
    APPENDIX_B_HEADING, APPENDIX_C_HEADING, CONFIG_PATH, CONTENTS_ITEM, INVENTORY_ID,
    INVENTORY_TITLE, config_entries, generate_complete_inventory, replace_appendix_block, severity_row,
)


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
    def test_drug_classes_agree_across_appendices(self):
        manual = SOURCE.read_text(encoding="utf-8")
        drugs = tomllib.loads(CONFIG_PATH.read_text(encoding="utf-8"))["introduction_days"]

        def rows(heading):
            section = manual.split("### " + heading + " ", 1)[1].split("\n### ", 1)[0]
            lines = [line for line in section.splitlines() if line.startswith("|")]
            return [line.strip("|").strip().split(" | ") for line in lines[2:]]

        catalogue = rows("A.2")
        properties = rows("B.2")
        self.assertCountEqual([row[0] for row in catalogue], list(drugs))
        self.assertCountEqual([row[0] for row in properties], list(drugs))
        group_members = {}
        for code, _, _, members in rows("A.3"):
            if code == "`other`":
                continue
            for drug in re.findall(r"`([a-z0-9_]+)`", members):
                self.assertNotIn(drug, group_members)
                group_members[drug] = code.strip("`")
        self.assertEqual(group_members, {row[0]: row[1] for row in properties})
        # A.2 uses readable names and A.3/B.2 use short codes.
        self.assertEqual(len({(group_members[d], name) for d, name in catalogue}),
                         len(set(group_members.values())))
        self.assertEqual(len({name for _, name in catalogue}), len(set(group_members.values())))
        self.assertEqual(dict(catalogue)["nalidixic_acid"], "Quinolones")

    def test_appendix_b_covers_every_config_key(self):
        config = tomllib.loads(CONFIG_PATH.read_text(encoding="utf-8"))
        manual = SOURCE.read_text(encoding="utf-8")
        centre = config["parameters"]["hospital_and_travel"]["hospitalization_symptomatic_infection_level_threshold"]
        self.assertIn(severity_row(centre), manual)
        contents, rest = manual.split(APPENDIX_B_HEADING, 1)
        self.assertEqual(contents.count(CONTENTS_ITEM), 1)
        appendix, following = rest.split(APPENDIX_C_HEADING, 1)
        self.assertEqual(re.findall(r"^### B\.(\d+) ", appendix, re.M),
                         [str(n) for n in range(1, 13)])
        inventory = appendix[appendix.index("### " + INVENTORY_TITLE):]
        self.assertNotIn("Complete AMR Configuration Inventory", following)
        self.assertEqual(hashlib.sha256(inventory.rstrip().encode()).digest(),
                         hashlib.sha256(generate_complete_inventory().rstrip().encode()).digest(),
                         "Refresh Appendix B after editing the configuration or the descriptions.")

        # Parse only the inventory. Check each full (section, literal key) once.
        # A repeated substring search across the whole manual is quadratic.
        def flatten(table, prefix=""):
            for key, value in table.items():
                if isinstance(value, dict):
                    yield from flatten(value, f"{prefix}.{key}" if prefix else key)
                else:
                    yield (prefix, key), value

        expected = dict(flatten(config))
        section = None
        for line in inventory.splitlines():
            if line == "##### Top level":
                section = ""
            elif line.startswith("##### "):
                section = re.fullmatch(r"##### `\[(.+)\]`", line)[1]
            elif line.startswith("| `"):
                key, literal, meaning = line[2:-2].split(" | ")
                location = (section, key.strip("`"))
                if location not in expected:
                    self.fail(f"Unexpected or duplicate configuration entry {location}")
                self.assertTrue(meaning.strip(), location)
                value = tomllib.loads("v = " + literal.strip("`"))["v"]
                self.assertEqual(value, expected.pop(location), location)
        if expected:
            self.fail(f"Missing {len(expected)} settings, starting with {next(iter(expected))}")

    def test_inventory_format_and_meaning(self):
        example = 'format_version = 2\n[parameters.example]\n"key.with.dots" = 0.000_000_001  # note\n'
        self.assertEqual(list(config_entries(example)), [
            ("", "format_version", "2", 2),
            ("parameters.example", "key.with.dots", "0.000_000_001", 1e-9),
        ])
        self.assertIn("model day", describe("introduction_days", "amikacin", 1))
        self.assertIn("above age 80", describe("parameters.mortality",
                                             "log_odds_mortality_per_year_of_age_squared", 1))
        self.assertIn("2 whole", describe("parameters.organism_example",
                                         "example_symptom_onset_delay_days", 2.5))
        self.assertIn("Inactive", describe("inactive.numeric",
                                          "drug_level_multiplier_x_when_coadministered_with_y", 1))
        with self.assertRaisesRegex(ValueError, "reviewed description"):
            describe("parameters.sepsis", "unknown_rate", 0)

    def test_refresh_preserves_next_heading(self):
        beginning = "# Manual\n\n## Contents\n\n- [Appendix C example](#c)\n\n"
        end = APPENDIX_C_HEADING + "\n\nKeep this text.\n"
        old = beginning + APPENDIX_B_HEADING + "\n\nOld text\n" + end
        block = APPENDIX_B_HEADING + "\n\n| key | value |\n| --- | --- |\n| a | b |\n"
        updated = replace_appendix_block(old, block)
        self.assertTrue(updated.endswith(block + "\n" + end))
        self.assertEqual(updated.count(CONTENTS_ITEM), 1)
        self.assertEqual(replace_appendix_block(updated, block), updated)

    def test_archive_points_to_current_manual(self):
        archive = SOURCE.parent.parent / SOURCE.name
        target = SOURCE.relative_to(archive.parent).as_posix()
        intro = archive.read_text(encoding="utf-8").partition("## Contents")[0]
        saved = archive.with_suffix(".html").read_text(encoding="utf-8").partition("<h2")[0]
        heading = intro.splitlines()[0].removeprefix("# ").strip()
        self.assertIn("archived", heading.casefold())
        self.assertIn(f">{heading}</h1>", saved)
        self.assertIn(f"]({target})", intro)
        self.assertIn(f'href="{target}"', saved)

    def test_current_offline_render(self):
        source = SOURCE.read_text(encoding="utf-8")
        html = OUTPUT.read_text(encoding="utf-8")
        self.assertEqual(hashlib.sha256(render(source).encode()).digest(),
                         hashlib.sha256(html.encode()).digest(), "Offline HTML is stale")
        self.assertIn(f'<h3 id="{INVENTORY_ID}">', html)
        self.assertIn('<h2 id="appendix-c-output-specification">', html)
        self.assertIn(hashlib.sha256(source.encode("utf-8")).hexdigest(), html)
        self.assertIn('id="contents"', html)
        self.assertIn("<table", html)
        self.assertIn("<math ", html)
        self.assertNotIn("AMRFORMULA", html)
        self.assertNotIn("<merror", html)
        links = Navigation()
        links.feed(html)
        links.close()
        self.assertFalse(links.targets - links.ids - links.names)

    def test_duplicate_id_and_legacy_name(self):
        render('# Example\n\n## Contents\n\n<a name="old"></a>\n\n[Old link](#old)')
        with self.assertRaisesRegex(ValueError, "Duplicate target"):
            render('# Example\n\n<div id="dup"></div>\n\n<div id="dup"></div>')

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
