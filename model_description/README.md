<a name="model-descriptions"></a>

# How AMR works

Read the [AMR manual](v3/MODEL_DESCRIPTION.md). Start with the
[overview](v3/MODEL_DESCRIPTION.md#11-framework-structure) to follow a
simulated day. The manual explains how people acquire infections, how
treatment affects them and how resistance changes over time.

- [Appendix B.12](v3/MODEL_DESCRIPTION.md#b12-complete-amr-configuration-inventory) lists every setting in the shared configuration.
- [Appendix C](v3/MODEL_DESCRIPTION.md#appendix-c-output-specification) explains the results.
- [Appendix D](v3/MODEL_DESCRIPTION.md#appendix-d-individual-level-variable-dictionary) describes what the model records about each person.

You can [make an offline copy](v3/README.md) with the equations and diagrams.

## Records for earlier runs

If your results came from the earlier engine, use the settings and
documentation saved with that run's revision. The [replay instructions](../README.md#runs-from-the-earlier-engine)
show how to use that revision. Check the [report definitions](../docs/V3_REPORTS.md)
before comparing results. A column can keep its name even when its meaning
changes. Hospital resistance profiles and local persistence also changed.

The [archived text](MODEL_DESCRIPTION.md), [saved HTML](MODEL_DESCRIPTION.html)
and [unfinished extension notes](DEFERRED_MODEL_EXTENSION.md) are here for
historical reference. The scripts in this folder apply to the archive.
Running `_md_to_html.py` creates `MODEL_DESCRIPTION.rebuilt.html` beside the
saved copy. Use the original checkout to reproduce the old appendix.
[Appendix D.4](v3/MODEL_DESCRIPTION.md#d4-looking-up-an-earlier-variable-name)
matches earlier variable names to the quantities AMR records today.
