"""Produce the Paper 1 review from one small, already validated AMR snapshot."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
import logging
from pathlib import Path

if __package__:
    from . import clinical_checks, episode_pathways as ep, paper_score as scoring, parse_calibration
else:
    import clinical_checks
    import episode_pathways as ep
    import paper_score as scoring
    import parse_calibration


TITLE = parse_calibration.PAPER_REVIEW_HEADER
STATUS = ("Invalid", "Hold", "Review", "Pending", "Limited", "Clear", "Checked")
RULES = (
    "Holds require clinical review before selection. A threshold crossing alone cannot establish "
    "implausibility. Confirm the phenotype, denominator, event timing, competing indications and "
    "reproducibility. One unresolved major concern precludes acceptance regardless of score. "
    "Clear applies only to the indicated screen. No run is automatically accepted."
)
METHOD = (
    "2022–2025, baseline policy. Each of 675 measurements earns up to 70% of its points for range "
    "agreement and 30% for proximity to the central estimate. Inside the range, agreement is full. "
    "Outside, divide the smaller of the value and nearest bound by the larger. For Figure 2 use "
    "10 / (10 + gap in percentage points) instead. Proximity falls linearly from full at the estimate "
    "to zero at the bound on the observed side. Figure 2 uses the original 20 or 30 percentage point "
    "half-width even when a range is clipped at 0% or 100%. The 589 resistance contrasts share four "
    "separate points for reproducing the gaps between non-overlapping ranges. The score ranks fits. "
    "The historical diagnostic score is separate."
)


Table = parse_calibration.ReviewTable


def _number(value, digits=2):
    return "Unavailable" if value is None else f"{value:.{digits}f}"


def _value(m):
    if isinstance(m, scoring.Contrast):
        if m.high.value is None or m.low.value is None:
            return "Missing"
        return f"{m.high.value-m.low.value:+.3g} pp"
    return "Missing" if m.value is None else f"{m.value:.5g}"


def _estimate(m):
    if isinstance(m, scoring.Contrast):
        return f"≥{m.high.low-m.low.high:.4g} pp"
    return f"{m.centre:.5g} ({m.low:.5g}–{m.high:.5g})"


def _changes(score, previous):
    lost = scoring.discrepancies(score)
    yield Table("20 largest losses of possible points",
                ("Comparison", "Model", "Estimate (range)", "Points lost"),
                [(m.key, _value(m), _estimate(m), f"{delta:.4f}") for delta, m, _ in lost[:20]],
                "Each entry is a contribution to the overall score. A contrast uses the second "
                "percentage minus the first. pp means percentage points.")
    if not previous:
        return
    changes = scoring.discrepancies(score, previous)
    for title, sign in (("10 largest improvements", 1), ("10 largest deteriorations", -1)):
        ordered = changes if sign == 1 else reversed(changes)
        yield Table(title, ("Comparison", f"Run {previous.run_id}", f"Run {score.run_id}", "Estimate (range)", "Points gained"),
                    [(m.key, _value(old), _value(m), _estimate(m), f"{delta:+.4f}")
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


def _share(n, denominator):
    if not denominator:
        return "—"
    pct = 100 * int(n) / int(denominator)
    return "<0.01%" if 0 < pct < .01 else f"{pct:.2f}%"


def _separation(score, previous):
    """Raw numbers of informative contrasts, independent of the group-weighted score."""
    def counts(run, axis):
        pairs = [p for p in run.patterns if axis is None or p.axis == axis]
        known = [p for p in pairs if p.high.value is not None and p.low.value is not None]
        direction = sum(p.high.value > p.low.value for p in known)
        full = sum(p.high.value - p.low.value >= p.high.low - p.low.high - 1e-9 for p in known)
        return (len(known), len(pairs) - len(known), direction, full, _share(full, len(known)))

    rows = []
    headers = ("Contrast", "Observed", "Missing", "Correct direction", "Full gap", "Full gap (%)")
    if previous:
        headers += (f"Full gap (%) · {previous.run_id}",)
    for axis, label in ((0, "Classes within organisms"), (1, "Organisms within classes"), (None, "Combined")):
        row = (label, *counts(score, axis))
        if previous:
            row += (counts(previous, axis)[-1],)
        rows.append(row)
    return Table("Resistance differences", headers, rows,
                 "Full gap requires the right direction and at least the distance between the nearest "
                 "ends of the two reference ranges. Each observed contrast counts once here. "
                 "The score still uses partial credit and equal weighting of eligible groups.")


def _site_tables(cohort):
    """Describe the same symptomatic cohorts as Figure 16 using unrounded counts."""
    def rates(label, row):
        n = int(ep.count(row, "symptomatic_community"))
        admitted = int(ep.count(row, "symptomatic_admitted"))
        ordinary = int(ep.count(row, "admitted_ordinary"))
        drug = int(ep.count(row, "admitted_drug"))
        per_thousand = tuple(f"{v * 1000 / cohort.years:.4g}" for v in (admitted, ordinary, drug))
        return (label, f"{n:,}", f"{admitted:,}", _share(admitted, n), *per_thousand, _share(drug, admitted))

    headers = ("Site", "Eligible", "Admitted", "Admitted (%)", "Total / 1,000 PY",
               "Ordinary / 1,000 PY", "Drug / 1,000 PY", "Drug share of admissions")
    note = ("Eligible episodes became symptomatic and were acquired outside hospital. "
            "Each contributes at most its first admission. PY means living person-years in the whole population. "
            "A single admission can involve several infections. A treatment-triggered entry can relate to another indication.")
    by_site = [rates(site, cohort.cells[:, i].sum(axis=0)) for i, site in enumerate(ep.SITES)]
    yield Table("Symptomatic episodes involving admission", headers, by_site, note)

    clinical, routes = [], []
    for site, organism, row in clinical_checks.site_groups(cohort):
        label = f"{site} · {organism}"
        n = int(ep.count(row, "symptomatic"))
        outcomes = tuple(_share(ep.count(row, key), n) for key in (
            "severe", "symptomatic_sepsis", "symptomatic_attended", "symptomatic_prescribed", "symptomatic_deaths"
        ))
        route = rates(label, row)
        flags = clinical_checks.site_flags(site, row)
        clinical.append((label, ", ".join(flags) or "—", f"{n:,}", f"{100*n/cohort.years:.4g}",
                         *outcomes, route[3]))
        routes.append(route)
    yield Table("Symptomatic illness by organism and primary site",
                ("Site and organism", "Review", "Symptomatic", "Per 100 PY", "Severe", "Sepsis",
                 "Consulted", "Prescribed", "Died", "Admitted"), clinical,
                "Outcomes use symptomatic episodes, except admission which uses the community subset. "
                "Deaths include any cause while the episode was active. Outcomes can overlap. "
                "Review highlights outcomes reaching 50% with at least 1,000 eligible episodes in urinary, "
                "skin, respiratory and gastrointestinal illness. These prompts add no holds or points. "
                "Rows include every observed pair. A dash in a percentage means no denominator.", fold=True)
    yield Table("Admission routes by organism and primary site",
                ("Site and organism", *headers[1:]), routes, note, fold=True)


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
    title = f"Paper 1 calibration score (70/30) · {_number(current)}/100" if current is not None else "Incomplete calibration score"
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
    if score.patterns:
        yield _separation(score, previous)
    if "episode_pathways" in run:
        yield from _site_tables(run["episode_pathways"])
    if current is not None:
        yield from _changes(score, previous)
    outliers = [c for c in checks if c.area.startswith("Outlier · ")]
    if outliers:
        yield Table("Resistance comparisons over 20 percentage points outside range",
                    ("Comparison", "Model vs range"), [(c.area.removeprefix("Outlier · "), c.detail) for c in outliers],
                    "A surveillance result can differ from resistance on all infection-days. These flags require "
                    "case-mix and definition checks before rejection.", fold=True)


def _public_reason(error, reasons):
    # Opt-in debug logging keeps the traceback outside both report formats.
    logging.getLogger(__name__).debug("Paper 1 review input error", exc_info=True)
    if isinstance(error, FileNotFoundError):
        return reasons["missing"]
    if isinstance(error, OSError):
        return reasons["unreadable"]
    return reasons["invalid"]


def evaluate(run, reference=None, sample=None):
    """Keep a missing comparator separate from missing observations."""
    score = scoring.calculate(run)
    try:
        if reference is None:
            reference = json.loads(scoring.REFERENCE.read_text(encoding="utf-8"))
        previous = score.with_reference(reference)
        previous.total()
    except (OSError, KeyError, TypeError, ValueError, OverflowError) as exc:
        note = _public_reason(exc, parse_calibration.COMPARISON_ERRORS)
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
    except (ValueError, KeyError, TypeError, OSError, IndexError, ZeroDivisionError, OverflowError) as exc:
        reason = _public_reason(exc, parse_calibration.REVIEW_ERRORS)
        return [Table("Incomplete Paper 1 review", ("Reason",), [(reason,)],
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


def html_report(sections, *, embedded=False):
    """Use the same table layout as Figure 1 for the standalone CLI."""
    if __package__:
        from .make_paper_tables import _review_html
    else:
        from make_paper_tables import _review_html
    return _review_html(sections, METHOD, embedded=embedded)


def append_review(snapshot, window):
    """Score a closed snapshot without another scan of the full simulation CSV."""
    run = parse_calibration.parse_file(snapshot)
    if "episode_pathways" not in run:
        return
    run["diagnostic_check"] = clinical_checks.diagnostic_check(window)
    sections = automatic(run)
    record = parse_calibration.review_record(run["meta"], sections, METHOD)
    with snapshot.open("a", encoding="utf-8", newline="\n") as handle:
        handle.write("\n" + text_report(sections))
        handle.write(record + "\n")
        handle.write("Stage 5B diagnostic check: " + run["diagnostic_check"] + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Review an AMR calibration snapshot without running the model.")
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--reference", type=Path, help="Use this calibration summary instead of the bundled comparator.")
    parser.add_argument("--journeys", type=Path, help="Optional matching journey CSV (format v3.5) for first-day sepsis checks.")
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
