"""Refresh the AMR parameter tables from the matching Rust source tree."""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path
import re
import subprocess
import tomllib

if __package__:
    from .parameter_descriptions import describe
else:
    from parameter_descriptions import describe


DOCS = Path(__file__).resolve().parent
REPO_ROOT = DOCS.parents[1]
MODEL_DESCRIPTION_PATH = DOCS / "MODEL_DESCRIPTION.md"
APPENDIX_B_HEADING = "## Appendix B — Parameter Reference"
APPENDIX_C_HEADING = "## Appendix C — Output Specification"
CONFIG_PATH = REPO_ROOT / "inputs" / "amr-config.toml"
INVENTORY_TITLE = "B.12 Complete AMR Configuration Inventory"
INVENTORY_ID = "b12-complete-amr-configuration-inventory"
CONTENTS_ITEM = f"    - [{INVENTORY_TITLE}](#{INVENTORY_ID})"

# Keep the sections in the same order as the TOML. Nested groups let a reader
# reach a particular matrix without paging through thousands of entries.
GROUPS = {
    "run": ("Run controls", "The top-level format version is separate from the settings in `[run]`."),
    "health": ("Population and health", "Log-odds terms enter the indicated calculation additively. An intercept gives the starting value before adjustments."),
    "care": ("Testing and treatment", "Starting a course, choosing a drug and assessing a response are separate decisions. See [Section 6](#6-antibiotic-treatment)."),
    "dynamics": ("Infection and resistance", "Infection level is a model measure of burden. Carriage, active infection and sepsis have separate records and outcomes."),
    "demography": ("Initial population weights", "The model samples a region and age band together. Negative ages represent births after day zero."),
    "introduction": ("Drug introduction dates", "Values are day numbers. Day zero is the start of 1930. Each model year contains 365 days."),
    "region": ("Regional settings", "Regional acquisition and age effects are separate terms. Home is a fallback lookup alongside the six geographical regions."),
    "syndrome": ("Syndrome settings", "Code 0 covers background prescribing. Codes 1–10 refer to the syndromes in [B.7](#b7-syndrome-parameters)."),
    "organism": ("Organism settings", "An organism-specific intercept replaces the corresponding default. Other terms can be additive. See [Section 3](#3-infection-acquisition)."),
    "drug": ("Drugs and organism pairs", "Potency describes baseline activity. The initiation multiplier weights drug choice after identification. A `before_YEAR` value applies up to the stated year, excluding that year."),
    "effects": ("Mechanism effects", "The class codes are listed in Appendix A.3. An explicit class value takes precedence over its general value where the effect applies."),
    "pairs": ("Organisms and mechanisms", "The values describe simulated events and how resistance profiles are assigned. The model also applies eligibility and context rules. See [Section 7](#7-resistance-dynamics)."),
    "transfer": ("Ordered transfer pairs", "The organism before `_to_` is the donor in the model. The reverse direction has its own entry. See [Section 9](#9-horizontal-gene-transfer-hgt)."),
    "historical": ("Inactive and conditional settings", "These read-only entries either have no effect in the baseline simulation or apply only under the conditions described below."),
}

SCALARS = {
    "health": {"age", "immune_status", "hospital_and_travel", "mortality", "sepsis", "vaccination"},
    "care": {"diagnostics", "antibiotic_initiation", "treatment_selection", "course_and_followup", "external_treatment", "toxicity"},
    "dynamics": {"bacterial_load", "microbiome", "transmission", "pathways", "resistance", "horizontal_transfer"},
}


def inventory_group(section: str) -> str:
    if section in ("", "run"):
        return "run"
    if section == "introduction_days":
        return "introduction"
    if section.startswith("inactive."):
        return "historical"
    name = section.removeprefix("parameters.")
    for group, sections in SCALARS.items():
        if name in sections:
            return group
    family = name.partition("_")[0]
    return {"mechanism": "effects", "mechanisms": "pairs", "hgt": "transfer"}.get(family, family)


def config_entries(text: str):
    """Pair each parsed scalar with its original one-line TOML representation.

    Section identifiers are simple names. A quoted key can contain literal dots,
    so never split a key such as shigella_spp._... on the dot.
    """
    data = tomllib.loads(text)
    section = ""
    table = data
    for number, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1]
            table = data
            for part in section.split("."):
                table = table[part]
            continue
        name, equals, literal = line.partition("=")
        key = name.strip().strip('"')
        if not equals or key not in table or isinstance(table[key], (dict, list)):
            raise ValueError(f"Unsupported entry on configuration line {number}")
        literal = literal.strip()
        if not isinstance(table[key], str):
            literal = literal.partition("#")[0].strip()
        elif not re.fullmatch(r'"[^"]*"', literal):
            raise ValueError(f"Unsupported text setting on configuration line {number}")
        if any(c in key + literal for c in "|`"):
            raise ValueError(f"Unsupported Markdown character on configuration line {number}")
        yield section, key, literal, table[key]


def generate_complete_inventory() -> str:
    groups = defaultdict(dict)
    total = 0
    for section, key, literal, value in config_entries(CONFIG_PATH.read_text(encoding="utf-8")):
        group = inventory_group(section)
        if group not in GROUPS:
            raise ValueError(f"Unknown inventory section [{section}]")
        meaning = describe(section, key, value)
        groups[group].setdefault(section, []).append(f"| `{key}` | `{literal}` | {meaning} |")
        total += 1
    sections = sum(len(tables) for tables in groups.values()) - 1  # exclude the document root
    out = [
        f"### {INVENTORY_TITLE}", "",
        f"The [configuration file](../../inputs/amr-config.toml) contains **{total:,} entries** "
        f"across **{sections} named sections** and the top-level `format_version` key. "
        "Use the links below or search for the exact key with **Ctrl+F**.", "",
        "TOML is the text format of the settings file. The tables preserve all digits, including trailing zeros. "
        "Underscores group digits. For a specific simulation, check its saved inputs "
        "and effective run settings. Every key listed here is required. For example, an organism uses "
        "the shared sepsis baseline only if the model defines no separate key for that organism. "
        "An explicit zero is a supplied value.", "",
        "| Go to | Entries |", "| --- | ---: |",
    ]
    tables = []
    for number, (group, (title, note)) in enumerate(GROUPS.items(), 1):
        heading = f"B.12.{number} {title}"
        anchor = heading.lower().replace(".", "").replace(" ", "-")
        count = sum(map(len, groups[group].values()))
        out.append(f"| [{heading}](#{anchor}) | {count:,} |")
        tables.extend(["", f"#### {heading}", "", note, ""])
        for section, entries in groups[group].items():
            table = f"`[{section}]`" if section else "Top level"
            tables.extend([f"##### {table}", "", "| Key | Configured value | Meaning |", "| --- | ---: | --- |"])
            tables.extend(entries)
            tables.append("")
        tables.append(f"[Back to the inventory](#{INVENTORY_ID})")
    return "\n".join(out + tables) + "\n\n"


def generate_appendix_markdown() -> str:
    original_inputs = CONFIG_PATH.read_bytes()
    result = subprocess.run(
        ["cargo", "run", "--locked", "--quiet", "--bin", "dump_parameter_appendix"],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    inventory = generate_complete_inventory()
    if original_inputs != CONFIG_PATH.read_bytes():
        raise RuntimeError("amr-config.toml changed while generating Appendix B. Run the updater again.")
    return result.stdout.strip() + "\n\n" + inventory


def replace_appendix_block(document_text: str, appendix_markdown: str) -> str:
    start = document_text.index(APPENDIX_B_HEADING)
    stop = document_text.index(APPENDIX_C_HEADING, start)
    anchor = '<a name="appendix-c-output-specification"></a>'
    anchor_start = document_text.rfind(anchor, start, stop)
    if anchor_start >= 0:
        stop = anchor_start
    prefix = document_text[:start]
    toc_end = prefix.index("- [Appendix C ")
    # Earlier drafts either had no contents entry or used the provisional B.14.
    contents = re.sub(
        r"^    - \[B\.(?:12|14) Complete AMR Configuration Inventory\].*\n",
        "", prefix[:toc_end], flags=re.MULTILINE,
    )
    prefix = contents + CONTENTS_ITEM + "\n" + prefix[toc_end:]
    # A blank line closes the last Markdown table before the next heading.
    return prefix + appendix_markdown.rstrip() + "\n\n" + document_text[stop:]


def severity_row(centre: float) -> str:
    width = min(.75, max(0., centre))
    return (f"| Severe-symptom threshold | Uniform around the configured centre of {centre:g}, "
            f"half-width {width:g} | One draw per general episode, giving {centre-width:g}–{centre+width:g}. "
            "The half-width cannot exceed a non-negative centre. |")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check the parameter tables without writing.")
    args = parser.parse_args()
    existing_text = MODEL_DESCRIPTION_PATH.read_text(encoding="utf-8")
    settings = tomllib.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    updated_text = replace_appendix_block(existing_text, generate_appendix_markdown())
    if settings != tomllib.loads(CONFIG_PATH.read_text(encoding="utf-8")):
        raise RuntimeError("The configuration changed while generating the manual. Run the updater again.")
    centre = settings["parameters"]["hospital_and_travel"]["hospitalization_symptomatic_infection_level_threshold"]
    updated_text, count = re.subn(r"^\| Severe-symptom threshold \|.*$", severity_row(centre),
                                  updated_text, flags=re.MULTILINE)
    if count != 1:
        raise RuntimeError("Expected exactly one severe-symptom threshold row in the manual.")
    if updated_text != existing_text:
        if args.check:
            raise SystemExit(
                "The AMR manual is out of date. From the repository root, run "
                "python3.13 model_description/v3/update_parameter_appendix.py"
            )
        if existing_text != MODEL_DESCRIPTION_PATH.read_text(encoding="utf-8"):
            raise RuntimeError("The manual changed during generation. Run the updater again.")
        MODEL_DESCRIPTION_PATH.write_text(updated_text, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
