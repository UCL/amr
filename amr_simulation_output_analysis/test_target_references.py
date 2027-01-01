"""The manual and portable paper pages share the same target evidence."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest
from unittest.mock import Mock, patch

from . import make_paper_tables as paper
from . import target_references as refs


class TargetReferenceTests(unittest.TestCase):
    def test_register_sources_are_in_both_the_manual_and_figure_notes(self):
        root = Path(__file__).resolve().parents[1]
        manual = (root / "model_description/v3/MODEL_DESCRIPTION.md").read_text(encoding="utf-8")
        # The manual has its own explanations, but shares the ordered groups and citations.
        _, section = manual.split("#### Sources by paper figure\n")
        intro, *entries = section.split("\n#", 1)[0].strip().split("\n- ")
        self.assertTrue(intro.strip())
        self.assertEqual(len(entries), len(refs.GROUPS))
        for entry, (figures, _, _, keys) in zip(entries, refs.GROUPS):
            with self.subTest(figures=figures, sources=keys):
                labels, _, body = entry.partition(" · ")
                self.assertEqual(labels, "**" + ", ".join(figures.split()))
                prose, _, links = body.partition(" [")
                topic, _, description = prose.partition(".** ")
                self.assertTrue(topic.strip() and description.strip())
                citations = links.split(" · [")
                self.assertEqual(len(citations), len(keys.split()))
                for citation, key in zip(citations, keys.split()):
                    name, url = refs.SOURCES[key]
                    caption, _, target = citation.partition("](")
                    self.assertEqual(target, url + ")")
                    # The manual uses the short title for the pinned resistance register.
                    self.assertIn(caption, (name, name.removesuffix(" (frozen reference)")))

        pages = {row["stem"].split("/")[-1] for row in paper._REPORTS.values()}
        notes = "\n".join(note for stem in pages for note in refs.source_notes(stem))
        for key, (_, url) in refs.SOURCES.items():
            with self.subTest(key=key):
                self.assertIn(url, manual)
                self.assertIn(url, notes)
        for stage in ("i", "ii"):
            path = root / "docs/calibration/v3" / f"stage_5a_{stage}.json"
            evidence = json.loads(path.read_text(encoding="utf-8"))["sources"]
            for name, source in evidence.items():
                self.assertIn(source["url"], manual, name)
                self.assertIn(source["url"], notes, name)

    def test_figure_numbers_and_scope(self):
        for name in ("2i", "2ii", "2iii", "2A", "2B"):
            text = " ".join(refs.source_notes(f"Figure_{name}__comparison"))
            self.assertIn(refs.SOURCES["reg"][1], text)
        self.assertFalse(refs.source_notes("Figure_11__activity"))
        self.assertIn(refs.SOURCES["bppl"][1], " ".join(refs.source_notes("Figure_15__mortality")))
        self.assertIn(refs.SOURCES["ESBL"][1],
                      " ".join(refs.source_notes("Supplementary_Figure_S2__reservoir")))

    def test_verified_resistance_figure_names_the_register_once(self):
        from .test_figure_2_comparison import row, run, STEMS
        source = run(row("a", 3, 0))
        with TemporaryDirectory() as folder:
            agg = {"n_runs": 1, "meta": {"summary_reference_set": "amr.v3.summary.v2"}}
            paper.make_figure_2_paper_parts(
                agg, Path(folder), runs=[source], summary_mode="mean_ci", part="2iii"
            )
            path = Path(folder) / paper.FIGURES_DIRNAME / (STEMS["2iii"] + ".html")
            self.assertEqual(path.read_text(encoding="utf-8").count(refs.SOURCES["reg"][1]), 1)

    def test_saved_figure_has_its_own_links_and_unverified_headline_is_protected(self):
        with TemporaryDirectory() as folder:
            for tag, ref, key in [("1", "amr.v3.summary.v2", "gbd19"), ("1", "", None),
                                  ("13", "", "ferg"), ("15", "", "bppl")]:
                stem = f"Figure_{tag}__test"
                agg = {"meta": {"summary_reference_set": ref}}
                with patch.object(paper.plt, "close"):
                    paper._save_figure(Mock(), Path(folder), stem, "Test", "", [], agg=agg)
                page = (Path(folder) / paper.FIGURES_DIRNAME / f"{stem}.html").read_text(encoding="utf-8")
                if key:
                    self.assertIn(refs.SOURCES[key][1], page.split("class='footnotes'")[-1])
                else:
                    self.assertNotIn(refs.SOURCES["gbd19"][1], page)
                if tag == "13":
                    self.assertIn("not scoring inputs", page)
