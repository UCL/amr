"""Optional daily table protocol shared by manuscript providers.

A table belongs to one native Full input. Its owner supplies read-only
ordered rows and exact literal projections. All selection rules and
calculation windows stay with the report. Ordinary callers have no table.

Each view exposes path, days, names, columns, header_size and byte offsets.
check() verifies identity and check_prefixes(make_prefix) verifies every
day. text(names, start=0, stop=None, workers=1) returns original selected
fields in a binary stream. frame(names, start=0, stop=None, workers=1,
downcast=False) uses ordinary numeric types. inferred_frame(names) follows
the Paper parser, including the original tokens for long decimals.
"""
from contextlib import contextmanager
from contextvars import ContextVar
from pathlib import Path
import io

_active = ContextVar("report_daily_input", default=None)
export = ContextVar("paper_comparison_export", default=None)


@contextmanager
def use_table(table, run_id, *, exporter=None):
    table.check_prefixes(lambda day: f"{day},18,0,{run_id},")
    token = _active.set(table)
    drawing = export.set(exporter)
    try:
        yield
        table.check()
    finally:
        export.reset(drawing)
        _active.reset(token)


def current(path: Path):
    table = _active.get()
    if table is None or table.path != path.resolve():
        return None
    table.check()
    return table


def read_columns(table, columns, read):
    """Run the existing literal or explicitly typed parser on exact fields."""
    selected = sorted(columns, key=table.columns.__getitem__)
    cells = table.text(selected)
    output = io.BytesIO()
    output.write((",".join(selected) + "\n").encode("ascii"))
    output.write(cells.getbuffer())
    output.seek(0)
    return read(output)


def window(table, first, stop):
    # use_table checked every policy, run, schema and time step before this lookup.
    starts = table.offsets
    return tuple(table.names), tuple(
        (table.header_size + starts[i], starts[i + 1] - starts[i])
        for i in range(max(first, 0), min(stop, table.days))
    )
