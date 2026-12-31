"""Produce the Paper 1 review from one small, already validated V3 snapshot."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from html import escape
import json
from pathlib import Path

if __package__:
    from . import clinical_checks, paper_score as scoring, parse_calibration
else:
    import clinical_checks
    import paper_score as scoring
    import parse_calibration


TITLE = "Paper 1 calibration review (5B-v1)"
STATUS = ("Invalid", "Hold", "Review", "Pending", "Limited", "Clear", "Checked")
RULES = (
    "Holds require clinical review before selection. A threshold crossing alone cannot establish "
    "implausibility. Confirm the phenotype, denominator, event timing, competing indications and "
    "reproducibility. One unresolved major concern precludes acceptance regardless of score. "
    "Clear applies only to the indicated screen. No run is automatically accepted."
)
METHOD = (
    "2022–2025, baseline policy. 675 measurements plus 589 resistance contrasts. Full credit inside "
    "each range. Outside it, use the smaller of the simulated value and nearest bound divided by the "
    "larger. For resistance use 10 / (10 + gap in percentage points). Differences between non-overlapping "
    "ranges receive credit up to the minimum required gap. The score ranks fits and is not a probability. "
    "These working thresholds and weights are for Paper 1. The legacy diagnostic score is separate."
)


@dataclass
class Table:
    title: str
    headers: tuple
    rows: list
    note: str = ""
    fold: bool = False


def _number(value, digits=2):
    return "Unavailable" if value is None else f"{value:.{digits}f}"


def _value(m):
    if isinstance(m, scoring.Contrast):
        if m.high.value is None or m.low.value is None:
            return "Missing"
        return f"{m.high.value-m.low.value:+.3g} pp"
    return "Missing" if m.value is None else f"{m.value:.5g}"


def _range(m):
    if isinstance(m, scoring.Contrast):
        return f"≥{m.high.low-m.low.high:.4g} pp"
    return f"{m.low:.5g}–{m.high:.5g}"


def _changes(score, previous):
    lost = scoring.discrepancies(score)
    yield Table("20 largest losses of possible points",
                ("Comparison", "Model", "Range", "Points lost"),
                [(m.key, _value(m), _range(m), f"{delta:.4f}") for delta, m, _ in lost[:20]],
                "Each entry is a contribution to the overall score. A contrast uses the second "
                "percentage minus the first. pp means percentage points.")
    if not previous:
        return
    changes = scoring.discrepancies(score, previous)
    for title, sign in (("10 largest improvements", 1), ("10 largest deteriorations", -1)):
        ordered = changes if sign == 1 else reversed(changes)
        yield Table(title, ("Comparison", f"Run {previous.run_id}", f"Run {score.run_id}", "Range", "Points gained"),
                    [(m.key, _value(old), _value(m), _range(m), f"{delta:+.4f}")
                     for delta, m, old in ordered if sign * delta > 0][:10])


def _coverage(score):
    by_panel = defaultdict(Counter)
    for m in score.measures:
        position = ("Missing" if m.value is None else "Low" if m.value < m.low else
                    "High" if m.value > m.high else "Inside")
        counts = by_panel[m.panel]
        counts[position] += 1
        counts["Scored"] += int(m.weight > 0)
    fields = ("Inside", "Low", "High", "Missing")
    rows = []
    for key in ("1", "2i", "2ii", "2iii", "3", "4", "5", "13", "13 clinical", "16 clinical",
                "16", "16 hospital"):
        c = by_panel[key]
        valid = c["Inside"] + c["Low"] + c["High"]
        share = f"{100*c['Inside']/valid:.1f}%" if valid else "—"
        rows.append((key, *[c[f] for f in fields], share, c["Scored"]))
    return Table("Agreement with reference ranges", ("Figure", *fields, "Inside (%)", "Scored rows"), rows,
                 "Percentages use observed comparisons with a range. Missing scores never transfer weight. "
                 "Figure 16 clinical includes the two organism checks for interpretation. Figure 16 hospital "
                 "uses acquisition setting. Figure 15 reports its own descriptive WHO comparison.")


def tables(run, score, previous, *, sample=None, comparison_note=""):
    checks = list(clinical_checks.checks(run, score, sample))
    high = [c for c in checks if c.status in ("Hold", "Invalid")]
    if any(c.status == "Invalid" for c in high):
        state = "Invalid diagnostic evidence. Resolve before selection."
    elif high:
        state = "Hold for clinical review"
    elif score.total() is None:
        state = "Incomplete evidence"
    else:
        state = "Clinical sign-off pending"
    yield Table(f"{state} · run {score.run_id}", ("Status", "Screen", "Finding"),
                [(c.status, c.area, c.detail) for c in high],
                f"{len(high)} blocking signals. Related screens can overlap. " + RULES)
    current = score.total()
    title = f"Paper 1 calibration score · {_number(current)}/100" if current is not None else "Incomplete calibration score"
    columns = ("Component", "Weight", "Score / 100", "Points")
    if previous:
        columns += (f"Points · {previous.run_id}", "Change")
        comparison_note = f"Compared with run {previous.run_id} using the same score definition."
        if current is not None:
            comparison_note += f" Previous score {_number(previous.total())}. Change {current-previous.total():+.2f}."
    breakdown = []
    for name, weight in scoring.WEIGHTS.items():
        points = score.total(name)
        row = (name, f"{weight}%", _number(None if points is None else points * 100 / weight), _number(points))
        if previous:
            before = previous.total(name)
            row += (_number(before), "—" if points is None else f"{points-before:+.3f}")
        breakdown.append(row)
    yield Table(title, columns, breakdown, comparison_note)
    missing = [(m.key,) for m in score.measures if m.weight and m.value is None]
    if missing:
        yield Table("Missing scored measurements", ("Comparison",), missing,
                    "No overall score or comparative ranking. Other component scores are shown where complete.")
    other = [c for c in checks if c not in high and not c.area.startswith("Outlier · ")]
    yield Table("Review and data coverage", ("Status", "Screen", "Finding"),
                [(c.status, c.area, c.detail) for c in sorted(other, key=lambda c: STATUS.index(c.status))],
                "Percentage checks require at least 1,000 eligible episodes. Sepsis uses all acquisitions "
                "at the three primary sites, including those without ordinary symptoms. Admission uses "
                "symptomatic episodes acquired outside hospital. GI means gastrointestinal.")
    yield _coverage(score)
    if current is not None:
        yield from _changes(score, previous)
    outliers = [c for c in checks if c.area.startswith("Outlier · ")]
    if outliers:
        yield Table("Resistance comparisons over 20 percentage points outside range",
                    ("Comparison", "Model vs range"), [(c.area.removeprefix("Outlier · "), c.detail) for c in outliers],
                    "A surveillance result can differ from resistance on all infection-days. These flags require "
                    "case-mix and definition checks before rejection.", fold=True)


def evaluate(run, reference=None, sample=None):
    """Keep a missing comparator separate from missing observations."""
    score = scoring.calculate(run)
    try:
        if reference is None:
            reference = json.loads(scoring.REFERENCE.read_text(encoding="utf-8"))
        previous = score.with_reference(reference)
        previous.total()
    except (OSError, KeyError, TypeError, ValueError) as exc:
        note = f"Comparison unavailable. {exc}"
        previous = None
    else:
        note = ""
        if previous.run_id == score.run_id and all(
            m.value == old.value for m, old in zip(score.measures, previous.measures) if m.weight
        ):
            note = "This is the selected comparison run. No changes to show."
            previous = None
    return list(tables(run, score, previous, sample=sample, comparison_note=note))


def automatic(run):
    """An incomplete snapshot must not suppress unrelated paper outputs."""
    try:
        return evaluate(run)
    except (ValueError, KeyError, TypeError, OSError, IndexError, ZeroDivisionError) as exc:
        return [Table("Incomplete Paper 1 review", ("Reason",), [(str(exc),)],
                      "No ranking or clinical clearance. Check the baseline window, coverage and reference set.")]


def text_report(sections):
    lines = [TITLE]
    for group in sections:
        lines.extend(("", group.title, group.note))
        if not group.rows:
            lines.append("  None.")
            continue
        values = [group.headers] + [tuple(map(str, r)) for r in group.rows]
        widths = [max(map(len, col)) for col in zip(*values)]
        for row in values:
            lines.append("  | " + "  ".join(t.ljust(n) for t, n in zip(row, widths)).rstrip())
    return "\n".join(lines + ["", METHOD, ""])


_STYLE = """
.p1review{font:15px/1.5 system-ui,sans-serif;color:#19394a;max-width:1140px;margin:1.5rem auto;text-align:left}
.p1review h2{font-size:1.4rem;margin:1.3rem 0 .35rem}
.p1review p{margin:.35rem 0 .75rem}.p1review .sheet{overflow:auto;margin-bottom:1rem}
.p1review table{width:100%;border-collapse:collapse;font-size:14px;font-variant-numeric:tabular-nums}
.p1review td,.p1review th{background:white;color:#19394a;padding:7px 10px;text-align:left;
  border:0;border-bottom:1px solid #d9e2e6;vertical-align:top;white-space:normal}
.p1review th{background:#e7eff2;font-weight:600}.p1review summary{cursor:pointer;font-weight:bold}
.p1review .hold td:first-child,.p1review .invalid td:first-child{color:#92264a;font-weight:700}
.p1review .review td:first-child{color:#885100;font-weight:600}
.p1review .clear td:first-child,.p1review .checked td:first-child{color:#006758;font-weight:600}
.p1review .method{font-size:13px;color:#465c69}
"""


def html_report(sections, *, embedded=False):
    pieces = [f"<style>{_STYLE}</style><div class='p1review' id='paper-calibration'>"]
    if embedded:
        pieces.append("<details><summary>Paper 1 calibration · " + escape(sections[0].title)
                      + (" · " + escape(sections[1].title) if len(sections) > 1 else "") + "</summary>")
    for table in sections:
        title = escape(table.title)
        pieces.append(f"<details><summary>{title}</summary>" if table.fold else f"<h2>{title}</h2>")
        pieces.append(f"<p>{escape(table.note)}</p>")
        if table.rows:
            pieces.append("<div class='sheet'><table><thead><tr>" +
                          "".join(f"<th>{escape(c)}</th>" for c in table.headers) + "</tr></thead><tbody>")
            for row in table.rows:
                style = row[0].lower() if row[0] in STATUS else ""
                pieces.append(f"<tr class='{style}'>" + "".join(f"<td>{escape(str(x))}</td>" for x in row) + "</tr>")
            pieces.append("</tbody></table></div>")
        else:
            pieces.append("<p>None.</p>")
        if table.fold:
            pieces.append("</details>")
    pieces.append(f"<p class='method'>{escape(METHOD)}</p>")
    if embedded:
        pieces.append("</details>")
    pieces.append("</div>")
    return "\n".join(pieces)


def append_review(snapshot, window):
    """Score a closed snapshot without another scan of the full simulation CSV."""
    run = parse_calibration.parse_file(snapshot)
    if "episode_pathways" not in run:
        return
    run["diagnostic_check"] = clinical_checks.diagnostic_check(window)
    sections = automatic(run)
    with snapshot.open("a", encoding="utf-8", newline="\n") as handle:
        handle.write("\n" + text_report(sections))
        handle.write("Stage 5B diagnostic check: " + run["diagnostic_check"] + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Review a V3 calibration snapshot without running the model.")
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--reference", type=Path, help="Use this calibration summary instead of the bundled comparator.")
    parser.add_argument("--journeys", type=Path, help="Optional matched V3.5 journey CSV for first-day sepsis checks.")
    parser.add_argument("--output", type=Path, help="New offline HTML file. Otherwise print the review.")
    parser.add_argument("--export-reference", type=Path, help="Write a new comparison JSON for a complete run.")
    args = parser.parse_args(argv)
    run = parse_calibration.parse_file(args.snapshot)
    base = scoring.calculate(parse_calibration.parse_file(args.reference)).as_reference() if args.reference else None
    run_id = run["meta"].get("scoped_death_artifact_id", run["meta"]["run_id"])
    sample = clinical_checks.first_day_counts(args.journeys, run_id) if args.journeys else None
    sections = evaluate(run, reference=base, sample=sample)
    if args.output:
        with args.output.open("x", encoding="utf-8") as handle:
            handle.write('<!doctype html><html lang="en"><meta charset="utf-8">'
                         '<meta name="viewport" content="width=device-width,initial-scale=1">'
                         '<title>Paper 1 calibration review</title><body>' + html_report(sections) + '</body></html>')
    else:
        print(text_report(sections))
    if args.export_reference:
        ref = scoring.calculate(run).as_reference()
        with args.export_reference.open("x", encoding="utf-8", newline="\n") as handle:
            json.dump(ref, handle, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False)
            handle.write("\n")


if __name__ == "__main__":
    main()
