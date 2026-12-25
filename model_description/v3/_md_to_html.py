"""Render the checked-in Markdown manual as one offline HTML file."""

from __future__ import annotations

import argparse
import base64
import hashlib
from html import escape
from html.parser import HTMLParser
from pathlib import Path
import re
import sys

from latex2mathml.converter import convert
from markdown import Markdown

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "MODEL_DESCRIPTION.md"
OUTPUT = SOURCE.with_suffix(".html")
MATH = re.compile(r"\$\$(.+?)\$\$|\$([^$\n]+)\$", re.DOTALL)

# Only the two checked-in diagrams can be embedded. Keep the HTML usable
# offline without enabling arbitrary file or network loads.
DIAGRAMS = {
    f"../{name}": "data:image/svg+xml;base64," + base64.b64encode(
        (ROOT.parent / name).read_bytes()
    ).decode("ascii")
    for name in ("resistance_profile_at_acquisition.svg", "resistance_profile_library_lifecycle.svg")
}

STYLE = """
:root { color-scheme: light; font: 17px/1.6 system-ui,sans-serif; color: #243635; }
body { margin: 0; background: #f5f7f5; }
header { padding: 1rem max(4vw, calc(50vw - 34rem)); background: #133e38; color: white; }
header a { color: white; }
main { max-width: 68rem; margin: auto; padding: 1rem 4vw 4rem; background: white; }
img { display: block; max-width: 100%; height: auto; margin: 1.4rem auto; }
h1, h2, h3, h4 { color: #153f38; line-height: 1.23; margin-top: 1.6em; }
h1 { margin-top: .5em; font-size: clamp(1.8rem, 5vw, 2.7rem); }
h2 { border-bottom: 2px solid #a1bdb5; padding-bottom: .35rem; }
a { color: #056459; text-underline-offset: .15em; }
:focus-visible { outline: 3px solid #ad6000; outline-offset: 3px; }
:target { background: #fff2bf; }
p, li, td, th, code { overflow-wrap: anywhere; }
code { font-size: .91em; background: #f0f4f3; }
pre, math[display="block"], table { display: block; max-width: 100%; overflow-x: auto; }
table { border-collapse: collapse; font-size: .93rem; margin: 1rem 0; }
th, td { border: 1px solid #cedbd7; text-align: left; padding: .4rem .55rem; vertical-align: top; }
th { background: #143e38; color: white; }
tr:nth-child(even) { background: #f4f7f6; }
h5 { font-size: 1rem; color: #153f38; margin: 1.5rem 0 .5rem; overflow-wrap: anywhere; }
h5 + table { display: table; table-layout: fixed; width: 100%; margin-top: .5rem; }
h5 + table th:first-child { width: 40%; }
h5 + table th:nth-child(2) { width: 18%; }
@media (max-width: 650px) {
    h5 + table { font-size: .8rem; }
    h5 + table :is(th, td) { padding: .32rem; }
    h5 + table th:nth-child(2) { width: 22%; }
}
blockquote { margin-inline: 0; border-left: .3rem solid #bf8e36; padding-left: 1rem; }
@media print { table { display: table; font-size: 8pt; } main { padding: 0; } tr { break-inside: avoid; } }
"""


class Navigation(HTMLParser):
    """Check local links and prevent the manual from depending on an online renderer."""

    def __init__(self) -> None:
        super().__init__()
        self.ids: set[str] = set()
        self.names: set[str] = set()
        self.targets: set[str] = set()

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if tag in {"script", "iframe", "object", "embed", "link", "base"}:
            raise ValueError(f"Unexpected element {tag}")
        if any(k.startswith("on") for k in values) or "srcset" in values:
            raise ValueError(f"Unexpected executable or embedded resource in {tag}")
        if "src" in values and (tag != "img" or values["src"] not in DIAGRAMS.values()):
            raise ValueError(f"Unexpected executable or embedded resource in {tag}")
        if ident := values.get("id"):
            if ident in self.ids:
                raise ValueError(f"Duplicate target {ident}")
            self.ids.add(ident)
        if tag == "a" and (name := values.get("name")):
            self.names.add(name)
        if href := values.get("href"):
            if href.startswith("#"):
                self.targets.add(href[1:])
            elif re.match(r"(?i)\s*(javascript|data|file):", href):
                raise ValueError(f"Unsafe link {href}")


def render(source: str) -> str:
    # Protect TeX underscores and bars from Markdown interpretation. Native
    # MathML retains selectable equations without a client script or CDN.
    equations: list[str] = []
    marker = "AMRFORMULA"
    if marker in source:
        raise ValueError("Formula marker already present in the source")

    def math(match: re.Match[str]) -> str:
        expression = match.group(1) or match.group(2)
        display = "block" if match.group(1) else "inline"
        equations.append(convert(expression.strip(), display=display))
        return f"{marker}{len(equations)}END"

    body = Markdown(extensions=["tables", "fenced_code", "toc"]).convert(MATH.sub(math, source))
    for path, embedded in DIAGRAMS.items():
        body = body.replace(f'src="{path}"', f'src="{embedded}"')
    for index, content in enumerate(equations, start=1):
        token = f"{marker}{index}END"
        if body.count(token) != 1:
            raise ValueError(f"Cannot locate equation {index}")
        body = body.replace(token, content)

    digest = hashlib.sha256(source.encode("utf-8")).hexdigest()
    title = escape(source.splitlines()[0].lstrip("# ").strip())
    page = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<meta name="source-sha256" content="{digest}">
<title>{title}</title>
<style>{STYLE}</style>
</head>
<body>
<header>AMR · Model reference &nbsp; <a href="#contents">Contents</a> &nbsp; <a href="MODEL_DESCRIPTION.md">Markdown source</a></header>
<main>{body}</main>
</body>
</html>
"""
    links = Navigation()
    links.feed(page)
    links.close()
    if missing := links.targets - links.ids - links.names:
        raise ValueError(f"Broken manual links {sorted(missing)}")
    return page


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail on missing or outdated HTML")
    args = parser.parse_args()
    content = render(SOURCE.read_text(encoding="utf-8")).encode("utf-8")
    if args.check:
        if not OUTPUT.is_file() or OUTPUT.read_bytes() != content:
            print("Regenerate the HTML manual from its Markdown source.", file=sys.stderr)
            return 1
    else:
        OUTPUT.write_bytes(content)
    print(f"{OUTPUT.name} verified against {SOURCE.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
