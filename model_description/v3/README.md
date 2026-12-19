# V3 model description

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
Commit the Markdown source and leave the generated V3 page local.

The tests check the document digest, heading links, equations and file links.
The earlier paper pages display their original SVGs where no PNG was published.

## Refresh Appendix B

Rendering alone leaves the parameter tables unchanged. To update them,
use a clean checkout with Rust and Cargo. Run the following from its root.

```bash
.venv-docs/bin/python model_description/v3/update_parameter_appendix.py
git diff -- model_description/v3/MODEL_DESCRIPTION.md
```

The updater runs `cargo run --locked --quiet --bin dump_parameter_appendix`
and replaces the Markdown from the Appendix B heading up to Appendix C.
Review the changes against [the model inputs](../../inputs/amr-config.toml)
before regenerating the page. The appendix shows selected defaults.
For a particular run, consult the saved inputs and effective configuration.
