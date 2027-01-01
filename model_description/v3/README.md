# AMR model description

Read the [Markdown manual](MODEL_DESCRIPTION.md) directly or generate an
offline HTML copy. The renderer converts equations to MathML and includes
the source digest. Open the result in a browser with native MathML support.
Keep it alongside the source to follow links to other files.

## Render and check

Run from the repository root with Python 3.13 on Linux. Keep the rendering
environment separate from the analysis environment.

```bash
python3.13 -m venv .venv-docs
py=.venv-docs/bin/python
"$py" -m pip install --require-hashes -r model_description/v3/requirements-docs.txt
"$py" model_description/v3/_md_to_html.py
"$py" model_description/v3/_md_to_html.py --check
"$py" model_description/v3/test_render.py
```

The renderer writes `model_description/v3/MODEL_DESCRIPTION.html`. The
`--check` command compares bytes and fails if the HTML is missing or stale.
Commit the Markdown source and leave the generated page local.

The tests check the document digest, heading links, equations and file links.
The earlier paper pages display their original SVGs where no PNG was published.

## Refresh Appendix B

After editing [the shared settings](../../inputs/amr-config.toml), run this
from the repository root with Python 3.13, Rust and Cargo. The updater uses
the Python standard library and needs no HTML rendering packages.

```bash
python3.13 model_description/v3/update_parameter_appendix.py
git diff -- inputs/amr-config.toml model_description/v3/MODEL_DESCRIPTION.md
```

Review the changed rows and commit both files together. Rendering HTML alone
leaves the parameter tables unchanged.

The updater also refreshes the severe-symptom threshold and its range in section 4.
The `--check` option compares these values and all of Appendix B without writing.
The updater runs `cargo run --locked --quiet --bin dump_parameter_appendix`
for B.1–B.11. It then builds [B.12](MODEL_DESCRIPTION.md#b12-complete-amr-configuration-inventory)
from [the model inputs](../../inputs/amr-config.toml), keeping the section names,
literal keys and exact values, including digit separators. The contents entry
is maintained by the updater. If you keep an offline HTML copy, regenerate it
and run the checks above.

To change an explanation, edit [the inventory descriptions](parameter_descriptions.py)
and refresh the appendix. Check new settings against the Rust rule that reads them.
The updater stops on an unrecognised family or a change to the settings during the
refresh. The tests compare every section, key and value with the TOML and check that
the Appendix C heading still renders. For a particular run, consult its saved
inputs and effective configuration.
