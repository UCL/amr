"""Diagnostic outcomes among attended incident infections in the Figure 16 window."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

try:
    from .episode_pathways import SITES
    from .sti_treatment import LAST_DAY
except ImportError:
    from episode_pathways import SITES
    from sti_treatment import LAST_DAY

COLUMN = "diagnostic_contact_window"
FIRST_DAY = LAST_DAY - 1459
# One row per primary site. See genotype_epoch/pathways.rs.
FIELDS = ("attended", "identified", "ordered", "before", "on", "after",
          "detached", "id_only", "ast_known")


def decode(frame: pd.DataFrame) -> pd.DataFrame:
    """Read one baseline run. A missing or incomplete cohort is never a zero."""
    if COLUMN not in frame or "time_step" not in frame:
        raise ValueError("Missing diagnostic contact window or day")
    day = frame["time_step"].astype(str)
    if (len(day) != 1460 or not day.str.fullmatch(r"[0-9]{1,8}").all()
            or sorted(day.astype(int)) != list(range(FIRST_DAY, LAST_DAY + 1))):
        raise ValueError("Diagnostic contacts need one baseline row per day in 2022–2025")
    final = day.astype(int).eq(LAST_DAY)
    if not frame.loc[~final, COLUMN].eq("0;0").all():
        raise ValueError("Unexpected diagnostic counts before the window closed")
    tokens = str(frame.loc[final, COLUMN].iloc[0]).split(";")
    if len(tokens) != len(SITES) * len(FIELDS) or not all(
            re.fullmatch("[0-9]{1,16}", v) for v in tokens):
        raise ValueError("Missing or invalid final diagnostic contact counts")
    counts = pd.DataFrame(np.array(tokens, dtype=np.int64).reshape(len(SITES), -1),
                          index=SITES, columns=FIELDS)
    c = counts
    invalid = ((c.identified > c.attended) | (c.ordered > c.identified)
               | (c.before + c.on + c.detached > c.ordered) | (c.after > c.detached)
               | (c.id_only + c.ast_known > c.identified) | (c.ast_known > c.before))
    if invalid.any():
        raise ValueError("Inconsistent diagnostic counts for " + ", ".join(c.index[invalid]))
    counts.loc["All sites"] = counts.sum()
    return counts


def tables(runs: list[pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Report counts and percentages as medians of run-specific values."""
    panels = []
    for c in runs:
        reports = c.before + c.on + c.after
        starts = c.id_only + c.ast_known
        panels.append(pd.DataFrame({
            "Attended": c.attended,
            "Identified": c.identified,
            "Identified / attended (%)": 100 * c.identified / c.attended.where(c.attended > 0),
            "AST ordered": c.ordered,
            "AST reported": reports,
            "AST reported / attended (%)": 100 * reports / c.attended.where(c.attended > 0),
            "Order without observed result": c.ordered - reports,
            "Results": reports,
            "Before clearance": c.before,
            "Before (%)": 100 * c.before / reports.where(reports > 0),
            "On clearance day": c.on,
            "On day (%)": 100 * c.on / reports.where(reports > 0),
            "After clearance": c.after,
            "After (%)": 100 * c.after / reports.where(reports > 0),
            "First targeted starts": starts,
            "ID only": c.id_only,
            "AST available": c.ast_known,
            "AST available / starts (%)": 100 * c.ast_known / starts.where(starts > 0),
        }))
    totals = pd.concat(panels).groupby(level=0, sort=False).median()
    totals = totals.loc[["All sites", *SITES]].rename_axis("Primary site")
    for name in totals:
        totals[name] = totals[name].map(
            lambda v: "—" if pd.isna(v) else
            f"{v:,.1f}" if name.endswith("(%)") or v % 1 else f"{v:,.0f}"
        )
    return (totals.iloc[:, :7].reset_index(), totals.iloc[:, 7:14].reset_index(),
            totals.iloc[:, 14:].reset_index())
